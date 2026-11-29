"""Lemmus：输入发现、manifest 与 barcode 身份。"""
from __future__ import annotations
from .io import project_temporary_parent, atomic_output, validate_file_outputs, stable_file_identity, file_stat_identity, assert_file_states_unchanged

import argparse
import csv
import gzip
import hashlib
import os
import re
import stat
import sys
import tempfile
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
import yaml
from .paths import PIPELINE_ROOT
from .config import (
    CONFIG_TEMPLATE_YAML,
    DD_CHEMISTRIES, MET3_MAP_URL, MET3_MAP_SHA256,
    DROPLET_WHITELIST_ROWS,
    DROPLET_WHITELIST_SHA256,
    MANIFEST_FIELDS,
    SAMPLE_ID_PATTERN,
    SAMPLE_MANIFEST_TEMPLATE,
    load_config,
    validate_config,
)
from .io import (
    has_complete_record,
    open_binary,
    read_fastq_record,
    iter_tree_files,
)


REQUIRED_COLUMNS = ('RNA_Barcode', 'PlateID', 'Cell_Order')


ALLOWED_BARCODE_LENGTHS = frozenset({8, 10})


class BarcodeConfigError(ValueError):
    """Raised when Barcode_Map.csv violates the standalone RNA contract."""


@dataclass(frozen=True)
class BarcodeAudit:
    lengths: tuple[int, ...]
    minimum_hamming_distance: int | None
    single_base_ambiguities: tuple[str, ...]


@dataclass(frozen=True)
class BarcodeEntry:
    rna_barcode: str
    plate_id: str
    cell_order: str
    line_number: int


@dataclass(frozen=True)
class BarcodeConfig:
    path: Path
    rows: tuple[BarcodeEntry, ...]
    rna_audit: BarcodeAudit

    @property
    def rna_barcodes(self) -> tuple[str, ...]:
        return tuple((row.rna_barcode for row in self.rows))


def _hamming(left: str, right: str) -> int:
    return sum((a != b for a, b in zip(left, right, strict=True)))


def _audit(barcodes: tuple[str, ...]) -> BarcodeAudit:
    distances = [_hamming(left, right) for index, left in enumerate(barcodes) for right in barcodes[index + 1:] if len(left) == len(right)]
    whitelist = set(barcodes)
    candidates: dict[str, set[str]] = {}
    for barcode in barcodes:
        for index, original in enumerate(barcode):
            for base in 'ACGT':
                if base == original:
                    continue
                observed = barcode[:index] + base + barcode[index + 1:]
                if observed not in whitelist:
                    candidates.setdefault(observed, set()).add(barcode)
    ambiguous = tuple(sorted((item for item, values in candidates.items() if len(values) > 1)))
    return BarcodeAudit(lengths=tuple(sorted({len(barcode) for barcode in barcodes})), minimum_hamming_distance=min(distances) if distances else None, single_base_ambiguities=ambiguous)


def load_barcode_config(path: str | Path, *, require_rna: bool=True) -> BarcodeConfig:
    barcode_path = Path(path).expanduser().resolve()
    try:
        handle = barcode_path.open(encoding='utf-8-sig', newline='')
    except OSError as exc:
        raise BarcodeConfigError(f'Cannot read Barcode_Map.csv: {barcode_path}') from exc
    with handle:
        reader = csv.DictReader(handle)
        fields = tuple(reader.fieldnames or ())
        if (not fields or any(not field or field != field.strip() for field in fields)
                or len({field.casefold() for field in fields}) != len(fields)):
            raise BarcodeConfigError('Barcode_Map.csv header has blank, duplicate or padded columns')
        missing = [field for field in REQUIRED_COLUMNS if field not in fields]
        if missing:
            raise BarcodeConfigError('Barcode_Map.csv is missing column(s): ' + ', '.join(missing))
        rows: list[BarcodeEntry] = []
        seen_barcodes: set[str] = set()
        seen_plates: set[str] = set()
        seen_orders: set[str] = set()
        expected_length: int | None = None
        for line_number, raw in enumerate(reader, start=2):
            if None in raw or any(value is None for value in raw.values()):
                raise BarcodeConfigError(f'Barcode_Map.csv line {line_number} field count differs from its header')
            barcode = str(raw.get('RNA_Barcode', '') or '').strip()
            plate_id = str(raw.get('PlateID', '') or '').strip()
            cell_order = str(raw.get('Cell_Order', '') or '').strip()
            if not barcode and (not require_rna):
                continue
            if set(barcode) - set('ACGT') or len(barcode) not in ALLOWED_BARCODE_LENGTHS:
                raise BarcodeConfigError(f'Barcode_Map.csv line {line_number} has invalid RNA_Barcode {barcode!r}')
            expected_length = len(barcode) if expected_length is None else expected_length
            if len(barcode) != expected_length:
                raise BarcodeConfigError('RNA barcodes must use one uniform length')
            if not plate_id or not cell_order:
                raise BarcodeConfigError(f'Barcode_Map.csv line {line_number} requires PlateID and Cell_Order')
            if barcode in seen_barcodes:
                raise BarcodeConfigError(f'Duplicate RNA_Barcode: {barcode}')
            if plate_id in seen_plates:
                raise BarcodeConfigError(f'Duplicate PlateID: {plate_id}')
            if cell_order in seen_orders:
                raise BarcodeConfigError(f'Duplicate Cell_Order: {cell_order}')
            seen_barcodes.add(barcode)
            seen_plates.add(plate_id)
            seen_orders.add(cell_order)
            rows.append(BarcodeEntry(barcode, plate_id, cell_order, line_number))
    if require_rna and (not rows):
        raise BarcodeConfigError('Barcode_Map.csv contains no RNA barcodes')
    barcodes = tuple((row.rna_barcode for row in rows))
    audit = _audit(barcodes)
    # Hard gate mirroring the DNA pipeline contract: a minimum pairwise Hamming
    # distance <=2 makes unique Hamming-1 correction impossible, so the map is
    # rejected up front instead of mis-correcting later in alevin-fry/DARLIN.
    if barcodes and audit.minimum_hamming_distance is not None and audit.minimum_hamming_distance <= 2:
        raise BarcodeConfigError(
            'Barcode_Map.csv minimum pairwise Hamming distance is '
            f'{audit.minimum_hamming_distance}; whitelist correction requires >2'
        )
    return BarcodeConfig(barcode_path, tuple(rows), audit)


def write_rna_whitelist(config: BarcodeConfig, output_path: str | Path) -> Path:
    output = Path(output_path).expanduser().resolve()
    validate_file_outputs((config.path,), (output,))
    output.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=f'.{output.name}.', dir=project_temporary_parent(output), text=True)
    try:
        with os.fdopen(fd, 'w', encoding='utf-8', newline='\n') as handle:
            for barcode in config.rna_barcodes:
                handle.write(barcode + '\n')
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, output)
    except BaseException:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise
    return output


REQUIRED_MANIFEST_FIELDS = MANIFEST_FIELDS[:3]


FASTQ_PATTERNS = (
    re.compile(r'(?P<sample>.+)\.R(?P<read>[12])\.raw\.f(?:ast)?q\.gz$', re.I),
    re.compile(r'(?P<sample>.+)_L\d{3}_R(?P<read>[12])_\d{3}\.f(?:ast)?q\.gz$', re.I),
    re.compile(r'(?P<sample>.+)_R(?P<read>[12])(?:_\d{3})?\.f(?:ast)?q\.gz$', re.I),
    re.compile(r'(?P<sample>.+)_(?P<read>[12])\.f(?:ast)?q\.gz$', re.I),
)


def parse_fastq_name(path: Path) -> tuple[str | None, str | None]:
    for pattern in FASTQ_PATTERNS:
        match = pattern.match(path.name)
        if match:
            return (match.group('sample'), f"R{match.group('read')}")
    return (None, None)


def discover_fastq_pairs(raw_dir: str | Path) -> tuple[dict[str, dict[str, Path]], list[str]]:
    root_dir = Path(raw_dir)
    pairs: dict[str, dict[str, Path]] = {}
    warnings: list[str] = []
    invalid: set[str] = set()
    try:
        root_dir.stat()
    except FileNotFoundError:
        return ({}, [f'raw directory does not exist: {root_dir}'])
    for path in iter_tree_files(root_dir):
        if not path.name.lower().endswith(('.fastq.gz', '.fq.gz')):
            continue
        if not stat.S_ISREG(path.stat().st_mode):
            continue
        sample, read = parse_fastq_name(path)
        if sample is None or read is None:
            warnings.append(f'ignored FASTQ with unsupported name: {path}')
            continue
        entry = pairs.setdefault(sample, {})
        if read in entry and entry[read] != path:
            warnings.append(f'multiple {read} FASTQs for sample {sample}')
            invalid.add(sample)
        else:
            entry[read] = path
    complete: dict[str, dict[str, Path]] = {}
    for sample, reads in sorted(pairs.items()):
        if sample in invalid:
            continue
        if set(reads) == {'R1', 'R2'}:
            complete[sample] = {'R1': reads['R1'], 'R2': reads['R2']}
        else:
            warnings.append(f'incomplete FASTQ pair for sample {sample} under {root_dir}')
    return (complete, warnings)


def require_fastq_pairs(raw_dir: str | Path, label: str, *, allow_empty: bool=False) -> dict[str, dict[str, Path]]:
    pairs, warnings = discover_fastq_pairs(raw_dir)
    if warnings:
        raise ValueError(f'Invalid {label} FASTQ inventory: ' + '; '.join(warnings))
    if not pairs and (not allow_empty):
        raise ValueError(f'No paired {label} FASTQ files were discovered under {raw_dir}')
    return pairs


def read_manifest(path: str | Path, *, expected_protocol: str | None = None) -> tuple[list[str], list[dict[str, str]]]:
    manifest = Path(path)
    with manifest.open(encoding='utf-8-sig', newline='') as handle:
        delimiter = '\t' if manifest.suffix.lower() in {'.tsv', '.txt'} else ','
        reader = csv.DictReader(handle, delimiter=delimiter)
        fields = list(reader.fieldnames or [])
        if (not fields or any(not field or field != field.strip() for field in fields)
                or len({field.casefold() for field in fields}) != len(fields)):
            raise ValueError('sample_manifest.tsv header has blank, duplicate or padded columns')
        missing = [field for field in REQUIRED_MANIFEST_FIELDS if field not in fields]
        if missing:
            raise ValueError('sample_manifest.tsv is missing column(s): ' + ', '.join(missing))
        rows = []
        sample_lines: dict[str, int] = {}
        for line_number, raw in enumerate(reader, start=2):
            if None in raw or any(value is None for value in raw.values()):
                raise ValueError(f'sample_manifest.tsv line {line_number} field count differs from its header')
            row = {field: (raw.get(field) or '').strip() for field in fields}
            if expected_protocol and row.get('protocol') and row['protocol'] != expected_protocol:
                raise ValueError(
                    f"{manifest} line {line_number}: protocol {row['protocol']!r} disagrees with "
                    f"pipeline_mode {expected_protocol!r}; correct the manifest protocol or project config"
                )
            for field in ('sample_id', 'rna_sample', 'darlin_sample'):
                value = row.get(field, '')
                if (field == 'sample_id' or value) and not SAMPLE_ID_PATTERN.fullmatch(value):
                    raise ValueError(f"sample_manifest.tsv line {line_number} has invalid {field} {value!r}")
            previous_line = sample_lines.get(row['sample_id'])
            if previous_line is not None:
                raise ValueError(f"sample_manifest.tsv has duplicate sample_id {row['sample_id']!r} on lines {previous_line} and {line_number}")
            sample_lines[row['sample_id']] = line_number
            rows.append(row)
    return (fields, rows)


def map_fastq_pairs_to_manifest(pairs: Mapping[str, Mapping[str, Path]], rows: list[dict[str, str]], *, column: str, label: str) -> dict[str, dict[str, object]]:
    mapped: dict[str, dict[str, object]] = {}
    declared_raw: set[str] = set()
    for row in rows:
        raw_sample = row.get(column, '')
        if not raw_sample:
            continue
        sample_id = row['sample_id']
        if raw_sample in declared_raw or sample_id in mapped:
            raise ValueError(f'Duplicate {label} mapping in sample_manifest.tsv: {raw_sample}')
        declared_raw.add(raw_sample)
        if raw_sample not in pairs:
            raise ValueError(f'{label} sample lacks paired FASTQ files: {raw_sample}')
        mapped[sample_id] = {'R1': pairs[raw_sample]['R1'], 'R2': pairs[raw_sample]['R2'], 'raw_sample': raw_sample, 'sample_id': sample_id}
    extras = sorted(set(pairs) - declared_raw)
    if extras:
        raise ValueError(f'Paired {label} FASTQs have no manifest mapping: ' + ', '.join(extras))
    return mapped


def darlin_source_roles(rows, *, include_rna: bool):
    """从当前manifest生成实际DAG来源角色；名称本身不定义生物学来源。"""
    if type(include_rna) is not bool:
        raise ValueError('DARLIN.include_rna_fastq must be a boolean')
    roles = {row['sample_id']:(row['sample_id'], 'targeted') for row in rows if row['darlin_sample']}
    if include_rna:
        for row in rows:
            if row['rna_sample'] and row['darlin_sample']:
                source = row['sample_id']+'__RNA'
                if source in roles:
                    raise ValueError(f'RNA-derived DARLIN source conflicts with another DARLIN sample: {source}')
                roles[source] = row['sample_id'], 'rna_rescue'
    return roles


def refresh(project: Path, *, dry_run: bool=False) -> list[dict[str, str]]:
    project = project.expanduser().resolve()
    def identity(path):
        try:
            return stable_file_identity(path)
        except FileNotFoundError:
            return None
    config_path = project/'00_config/config.yaml'
    config_identity = identity(config_path)
    config = load_config(config_path) if config_identity is not None else {}
    def configured_path(value):
        path = Path(value).expanduser()
        return path if path.is_absolute() else project/path
    manifest = configured_path(config.get('sample_manifest','00_config/sample_manifest.tsv'))
    expected_inputs = {config_path:config_identity,manifest:identity(manifest)}
    protocol = config.get('pipeline_mode')
    fieldnames = list(MANIFEST_FIELDS)
    if protocol in DD_CHEMISTRIES:
        fieldnames.append('protocol')
    existing: list[dict[str, str]] = []
    if expected_inputs[manifest] is not None:
        fields, existing = read_manifest(manifest, expected_protocol=protocol)
        fieldnames = list(dict.fromkeys([*fields,*fieldnames]))
    def check_inputs():
        for path, expected in expected_inputs.items():
            if identity(path) != expected:
                raise ValueError(f'Manifest refresh input changed before commit: {path}')
    by_rna = {row['rna_sample']: row for row in existing if row.get('rna_sample')}
    by_darlin = {row['darlin_sample']: row for row in existing if row.get('darlin_sample')}
    rna, rna_warnings = discover_fastq_pairs(configured_path(config.get('raw_data_dir','01_raw/RNA')))
    darlin, darlin_warnings = discover_fastq_pairs(configured_path(config.get('DARLIN',{}).get('fastq_dir') or '01_raw/DARLIN'))
    warnings = rna_warnings + darlin_warnings
    if warnings:
        raise ValueError('; '.join(warnings))
    sources = [config_path,*(pair[mate] for pairs in (rna,darlin)
                            for pair in pairs.values() for mate in ('R1','R2'))]
    if config.get('barcode_map'):
        sources.append(configured_path(config['barcode_map']))
    validate_file_outputs(sources,[manifest])
    rows: list[dict[str, str]] = []
    used: set[int] = set()
    for raw_sample in sorted(rna):
        row = by_rna.get(raw_sample)
        if row is None and raw_sample in by_darlin:
            row = by_darlin[raw_sample]
            row['rna_sample'] = raw_sample
        if row is None:
            row = {'sample_id': raw_sample, 'rna_sample': raw_sample, 'darlin_sample': raw_sample if raw_sample in darlin else '', 'species': '', 'notes': ''}
        used.add(id(row))
        rows.append({field: row.get(field, '') for field in fieldnames})
    for raw_sample in sorted(darlin):
        if any((row['darlin_sample'] == raw_sample for row in rows)):
            continue
        row = by_darlin.get(raw_sample)
        if row is None and raw_sample in by_rna:
            row = by_rna[raw_sample]
            row['darlin_sample'] = raw_sample
        if row is None:
            row = {'sample_id': raw_sample, 'rna_sample': '', 'darlin_sample': raw_sample, 'species': '', 'notes': ''}
        used.add(id(row))
        rendered = {field: row.get(field, '') for field in fieldnames}
        for index, existing_row in enumerate(rows):
            if existing_row['sample_id'] == rendered['sample_id']:
                rows[index] = rendered
                break
        else:
            rows.append(rendered)
    stale = [row['sample_id'] for row in existing if id(row) not in used]
    if stale:
        raise ValueError('Manifest contains samples absent from current RNA/DARLIN FASTQs: ' + ', '.join(stale))
    if protocol in DD_CHEMISTRIES:
        for row in rows:
            row['protocol'] = protocol
    if dry_run:
        check_inputs()
        writer = csv.DictWriter(sys.stdout, fieldnames=fieldnames, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    else:
        with atomic_output(manifest,project_dir=project) as temporary:
            with temporary.open('w', encoding='utf-8', newline='') as handle:
                writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter='\t', lineterminator='\n')
                writer.writeheader()
                writer.writerows(rows)
            check_inputs()
    return rows


def manifest_refresh_main(argv: list[str] | None=None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument('--project', type=Path, required=True)
    parser.add_argument('--dry-run', action='store_true')
    args = parser.parse_args(argv)
    refresh(args.project, dry_run=args.dry_run)
    return 0


def droplet_whitelist_path(protocol: str = "DD-MET5") -> Path:
    return PIPELINE_ROOT / "resources/droplet" / DD_CHEMISTRIES[protocol].filename


def met3_map_path() -> Path:
    return PIPELINE_ROOT / "resources/droplet" / MET3_MAP_URL.rsplit("/", 1)[1]


def load_met3_barcode_pairs(path: Path | None = None) -> dict[str, str]:
    """Return the official DNA→RNA pairs. The DDV2 quantification whitelist is independent."""
    data = (path if path is not None else met3_map_path()).read_bytes()
    if hashlib.sha256(data).hexdigest() != MET3_MAP_SHA256:
        raise ValueError("DD-MET3 DNA/RNA pairing table SHA256 mismatch")
    reader = csv.reader(data.decode("ascii").splitlines())
    if next(reader) != ["gex_cb", "m_cb"]:
        raise ValueError("Invalid DD-MET3 pairing columns")
    rows = list(reader)
    pairs = {dna: rna for rna, dna in rows}
    if len(rows) != 248832 or len(pairs) != len(rows) or len(set(pairs.values())) != len(pairs):
        raise ValueError("Expected 248832 one-to-one DD-MET3 barcode pairs")
    return pairs


def barcode_map_projection(path: Path, barcode_column: str) -> tuple[tuple[str, str], ...]:
    """核对各模态自身条码，返回跨模态共享的孔位与顺序；不要求对方保存本模态条码。"""
    columns = ('plateid', barcode_column, 'cell_order')
    with path.open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.reader(handle)
        header = [field.strip().lower() for field in next(reader, [])]
        if not header or any(not field for field in header) or len(set(header)) != len(header):
            raise ValueError(f'{path}: Barcode_Map 表头为空或重复')
        if not set(columns).issubset(header):
            raise ValueError(f'{path}: Barcode_Map 缺少 {"/".join(columns)}')
        indices = [header.index(field) for field in columns]
        rows = []
        seen = [set() for _ in columns]
        for number, raw in enumerate(reader, 2):
            if len(raw) != len(header):
                raise ValueError(f'{path}:{number}: Barcode_Map 行列数与表头不一致')
            row = tuple(raw[index].strip() for index in indices)
            if any(not value for value in row):
                raise ValueError(f'{path}:{number}: Barcode_Map 身份为空')
            if any(value in values for value, values in zip(row, seen)):
                raise ValueError(f'{path}:{number}: Barcode_Map 身份重复')
            for value, values in zip(row, seen):
                values.add(value)
            rows.append((row[0], row[2]))
    if not rows:
        raise ValueError(f'{path}: Barcode_Map 没有数据行')
    return tuple(sorted(rows))


def check_cross_pipeline_alignment(pipeline_root: Path, dna_root: Path | None = None) -> None:
    """只读核对 Alopex 的 Cabernet 孔板映射与 Droplet 固定设计；显式错误路径必须失败。"""
    explicit = dna_root is not None
    dna_root = (dna_root if explicit else pipeline_root.parent / 'Alopex').expanduser().resolve()
    if not dna_root.is_dir():
        message = f'未找到 Alopex Pipeline ({dna_root})；Cabernet/Droplet 跨 Pipeline 对齐未验证'
        if explicit:
            raise ValueError(message)
        print(f'WARN: {message}（可用 DNA_PIPELINE_ROOT 指定）')
        return
    print(f'Alopex Pipeline: {dna_root}')
    rna_map = barcode_map_projection(pipeline_root / 'resources/Barcode_Map.csv', 'rna_barcode')
    dna_map = barcode_map_projection(dna_root / 'resources/Barcode_Map.csv', 'dna_barcode')
    if rna_map != dna_map:
        raise ValueError('Cabernet: Lemmus 与 Alopex 的 (PlateID, Cell_Order) 不一致')
    print(f'Cabernet Barcode_Map 跨 Pipeline 一致性: PASS ({len(rna_map)} cells)')
    rna_design = pipeline_root / 'resources/droplet/U3CB_methylation.txt.gz'
    dna_design = dna_root / 'resources/droplet_ME5_U3CB_methylation.txt.gz'
    for path in (rna_design, dna_design):
        if path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() != DROPLET_WHITELIST_SHA256:
            raise ValueError(f'Droplet: 固定 ME5 设计白名单 SHA256 不匹配: {path}')
    missing = [str(path) for path in (rna_design, dna_design) if not path.is_file()]
    if missing:
        print('WARN: Droplet 跨 Pipeline 对齐未验证；缺少固定设计白名单: ' + ', '.join(missing)
              + '；Lemmus 白名单由 core/doctor.sh calling 准备')
    else:
        print(f'DD-MET5 DNA/RNA 白名单一致：{DROPLET_WHITELIST_ROWS} barcodes')
    ddv2 = DD_CHEMISTRIES['DD-MET3']
    ddv2_path = pipeline_root / 'resources/droplet' / ddv2.filename
    pair_path = pipeline_root / 'resources/droplet' / MET3_MAP_URL.rsplit('/', 1)[-1]
    if not all(p.is_file() for p in (dna_design, ddv2_path, pair_path)):
        print('WARN: DD-MET3 跨 Pipeline 配对未验证；请准备 DNA 设计及 Lemmus calling 资源')
        return
    pairs = load_met3_barcode_pairs(pair_path)
    dna = load_droplet_whitelist(dna_design, 'DD-MET5')
    rna = load_droplet_whitelist(ddv2_path, 'DD-MET3')
    if pairs.keys() - dna:
        raise ValueError('DD-MET3 配对表包含 DNA 设计外的条码')
    print(f'DD-MET3: {len(pairs)} pairs, {sum(cb not in rna for cb in pairs.values())} RNA barcodes outside DDV2')


def load_droplet_whitelist(path: Path, protocol: str = "DD-MET5") -> set[str]:
    design = DD_CHEMISTRIES[protocol]
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != design.whitelist_sha256:
        raise ValueError(f"{protocol} design whitelist SHA256 mismatch")
    values = gzip.decompress(raw).decode("ascii").splitlines()
    whitelist = set(values)
    valid = re.compile(f"[{design.barcode_alphabet}]{{17}}").fullmatch
    if len(values) != design.whitelist_rows or len(whitelist) != len(values) or not all(map(valid, values)):
        raise ValueError(f"Invalid {protocol} design whitelist")
    return whitelist


def _barcode_map_digest(path):
    """Return (sha256_hex, data_row_count) stamping which Barcode_Map built a result."""
    import hashlib
    digest = hashlib.sha256()
    row_count = 0
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(chunk)
    with Path(path).open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.reader(handle, strict=True)
        next(reader, None)
        row_count = sum(1 for row in reader if row)
    return (digest.hexdigest(), row_count)


def validate_barcode_map_provenance(frame, barcode_map):
    """clone与RNA跨来源关联前核对实际map来源，不以同名孔位代替来源证明。"""
    identity = stable_file_identity(barcode_map)
    expected_sha, expected_rows = _barcode_map_digest(barcode_map)
    if not {'Barcode_Map_SHA256','Barcode_Map_Rows'}.issubset(frame):
        raise ValueError('DARLIN clone lacks Barcode Map source provenance; rerun build-clone-table')
    if (not frame['Barcode_Map_SHA256'].eq(expected_sha).all()
            or not frame['Barcode_Map_Rows'].eq(str(expected_rows)).all()):
        raise ValueError('DARLIN clone Barcode Map provenance differs from the current source; rerun build-clone-table')
    if expected_sha != identity[0] or stable_file_identity(barcode_map) != identity:
        raise ValueError('Barcode Map source changed while reading DARLIN clone provenance')


def assert_fastq_main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fastq", type=Path, help="FASTQ or FASTQ.gz to validate.")
    parser.add_argument("label", help="Human-readable label used in error messages.")
    args = parser.parse_args(argv)

    if not args.fastq.exists():
        parser.error(f"{args.label} does not exist: {args.fastq}")
    if not has_complete_record(args.fastq):
        raise SystemExit(f"{args.label} has no complete FASTQ records: {args.fastq}")
    print(f"{args.label} contains FASTQ records: {args.fastq}")
    return 0


CARLIN_5PRIME_SEEDS = (
    b"AGCTGTACAAGTAAGCGGC",  # cCARLIN
    b"TCGGTACCTCGCGAA",      # Tigre
    b"GTACAAGTAAAGCGGCC",    # Rosa
)


def _rna_prefilter_seed_hit(sequence, seed):
    """Cheap high-recall prefilter; the full indel-aware check happens later."""
    if seed in sequence:
        return True
    # Two separated conserved sub-seeds make one sequencing error/1-bp indel
    # unlikely to erase both anchors, while avoiding DP across every RNA read.
    flank = max(7, min(10, len(seed) // 2))
    return seed[:flank] in sequence or seed[-flank:] in sequence


def prefilter(args: argparse.Namespace) -> None:
    """Stream paired FASTQ and keep reads whose R1 contains a DARLIN seed."""
    input_r1 = Path(args.input_r1)
    input_r2 = Path(args.input_r2)
    output_r1 = Path(args.output_r1)
    output_r2 = Path(args.output_r2)
    metrics = Path(args.metrics)
    validate_file_outputs((input_r1, input_r2), (output_r1, output_r2, metrics))
    input_states = {path: file_stat_identity(path) for path in (input_r1, input_r2)}
    from .read_fate import normalize_read_id

    total = 0
    kept = 0
    seed_counts = {seed: 0 for seed in CARLIN_5PRIME_SEEDS}

    with atomic_output(metrics) as metrics_tmp, atomic_output(output_r2) as r2_tmp, atomic_output(output_r1) as r1_tmp:
        with open_binary(input_r1) as r1_in, open_binary(input_r2) as r2_in, gzip.open(
            r1_tmp, "wb", compresslevel=1
        ) as r1_out, gzip.open(r2_tmp, "wb", compresslevel=1) as r2_out:
            while True:
                r1 = read_fastq_record(r1_in)
                r2 = read_fastq_record(r2_in)
                if r1 is None and r2 is None:
                    break
                if r1 is None or r2 is None:
                    raise ValueError("R1/R2 FASTQ record counts differ")
                if normalize_read_id(r1[0]) != normalize_read_id(r2[0]):
                    raise ValueError("R1/R2 read-ID mismatch before RNA DARLIN prefilter")

                total += 1
                sequence = r1[1].strip().upper()
                matched = [seed for seed in CARLIN_5PRIME_SEEDS if _rna_prefilter_seed_hit(sequence, seed)]
                if not matched:
                    continue

                kept += 1
                for seed in matched:
                    seed_counts[seed] += 1
                r1_out.write(b"".join(r1))
                r2_out.write(b"".join(r2))

        with metrics_tmp.open("w") as handle:
            handle.write("sample\ttotal_reads\tkept_reads\tkept_fraction\tseed\tseed_reads\n")
            fraction = kept / total if total else 0.0
            for seed, count in seed_counts.items():
                seed_name = seed.decode("ascii")
                handle.write(f"{args.sample}\t{total}\t{kept}\t{fraction:.8f}\t{seed_name}\t{count}\n")
        assert_file_states_unchanged(input_states)
        # 两个 FASTQ 开始替换前撤旧完成证据，全部成功后由最外层提交 metrics。
        metrics.unlink(missing_ok=True)

    print(f"sample={args.sample}")
    print(f"total_reads={total}")
    print(f"kept_reads={kept}")
    print(f"kept_fraction={kept / total if total else 0.0:.8f}")


def prefilter_rna_darlin_main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-r1", required=True, help="Input RNA R1 FASTQ, plain or gzipped.")
    parser.add_argument("--input-r2", required=True, help="Input RNA R2 FASTQ, plain or gzipped.")
    parser.add_argument("--output-r1", required=True, help="Filtered R1 FASTQ.gz output.")
    parser.add_argument("--output-r2", required=True, help="Filtered R2 FASTQ.gz output.")
    parser.add_argument("--metrics", required=True, help="TSV metrics file describing kept DARLIN-seed reads.")
    parser.add_argument("--sample", required=True, help="Sample name written to the metrics file.")
    prefilter(parser.parse_args(argv))


def write_rna_whitelist_main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--barcode-map", type=Path)
    group.add_argument("--design-whitelist", type=Path)
    parser.add_argument("--protocol", choices=DD_CHEMISTRIES, default="DD-MET5")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)

    validate_file_outputs((args.barcode_map or args.design_whitelist,), (args.output,))

    if args.design_whitelist is not None:
        values = load_droplet_whitelist(args.design_whitelist, args.protocol)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with atomic_output(args.output) as temporary:
            temporary.write_text('\n'.join(sorted(values))+'\n')
        return 0

    config = load_barcode_config(args.barcode_map, require_rna=True)
    output = write_rna_whitelist(config, args.output)
    audit = config.rna_audit
    print(
        "RNA whitelist generated from project Barcode_Map.csv: "
        f"rows={len(config.rna_barcodes)} "
        f"lengths={','.join(str(length) for length in audit.lengths)} "
        f"minimum_raw_hamming={audit.minimum_hamming_distance} "
        f"single_base_ambiguities={len(audit.single_base_ambiguities)} "
        f"output={output}"
    )
    return 0


def init_project_main(argv=None):
    """初始化项目目录、当前模板与指向真实 Pipeline 的 launcher 软连接。"""
    parser = argparse.ArgumentParser(prog="lemmus init-project")
    parser.add_argument("--project", type=Path, default=Path.cwd())
    args = parser.parse_args(argv)
    project = args.project.resolve()
    config_path = project / "00_config/config.yaml"
    template_text = CONFIG_TEMPLATE_YAML
    validate_config(yaml.safe_load(template_text))
    if config_path.exists():
        existing = load_config(config_path)
        print(f"保留已有 {existing['pipeline_mode']} 配置: {config_path}")
    for relative in ("00_config", "01_raw/RNA", "01_raw/DARLIN", "02_work", "03_results", "04_logs", "05_tmp", "06_downstream"):
        (project / relative).mkdir(parents=True, exist_ok=True)
    defaults = {
        config_path: template_text,
        project / "00_config/sample_manifest.tsv": SAMPLE_MANIFEST_TEMPLATE,
        project / "00_config/Barcode_Map.csv": (PIPELINE_ROOT / "resources/Barcode_Map.csv").read_text(encoding="utf-8"),
    }
    for path, payload in defaults.items():
        if not path.exists():
            path.write_text(payload, encoding="utf-8")
    launcher = project / "run_pipeline.sh"
    pipeline_launcher = PIPELINE_ROOT / "core/run_pipeline.sh"
    if not launcher.exists() and not launcher.is_symlink():
        launcher.symlink_to(pipeline_launcher)
    elif not launcher.is_symlink():
        print(f"WARNING: {launcher} 已存在且不是软连接，未替换。")
    print(f"项目已初始化: {project}")
    print("下一步:")
    print("  1. 编辑 00_config/config.yaml 的 pipeline_mode（cabernet、DD-MET3 或 DD-MET5）及对应模块。")
    print("     Cabernet 检查 Barcode_Map.csv；RNA-only 设 cabernet.DARLIN.enabled=false。")
    print("     Droplet 使用 R1=CB17+UMI12、R2=cDNA；运行前用 core/doctor.sh calling 准备对应协议的环境、RNA 白名单和 DD-MET3 配对表。")
    print("     RNA FASTQ 放入 01_raw/RNA/，targeted DARLIN FASTQ 放入 01_raw/DARLIN/。")
    print("  2. ./run_pipeline.sh --refresh-manifest")
    print("  3. ./run_pipeline.sh --dry-run")
    print("  4. ./run_pipeline.sh")
    return 0
