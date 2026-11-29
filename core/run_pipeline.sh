#!/usr/bin/env bash
# Parse the complete launcher before starting a long-running controller.
# Bash must not resume reading this file at an obsolete offset after an edit.
rna_darlin_main() {
set -euo pipefail

# RNA_DARLIN_Pipeline 唯一运行入口：先解析项目软连接；macOS -> local；Linux/HPC login/compute -> Slurm executor。
rna_darlin_resolve_launcher_source() {
  local source="${BASH_SOURCE[0]}" directory target
  while [[ -L "$source" ]]; do
    directory="$(cd -P "$(dirname "$source")" && pwd)"
    target="$(readlink "$source")"
    if [[ "$target" == /* ]]; then
      source="$target"
    else
      source="$directory/$target"
    fi
  done
  directory="$(cd -P "$(dirname "$source")" && pwd)"
  printf '%s/%s\n' "$directory" "$(basename "$source")"
}
RNA_DARLIN_LAUNCHER_SOURCE="$(rna_darlin_resolve_launcher_source)"
RNA_DARLIN_PIPELINE_ROOT="$(cd "$(dirname "$RNA_DARLIN_LAUNCHER_SOURCE")/.." && pwd -P)"
export RNA_DARLIN_PIPELINE_ROOT PYTHONPATH="$RNA_DARLIN_PIPELINE_ROOT/core"
source "$RNA_DARLIN_PIPELINE_ROOT/core/doctor.sh"

usage() {
  cat <<'TXT'
用法: run_pipeline.sh [--init-project | --refresh-manifest | --dry-run|-n | --help]

无参数              正式运行当前项目
--init-project       在当前目录初始化项目后立即退出
--refresh-manifest   刷新 sample manifest 后立即退出
--dry-run, -n        只解析完整 DAG，不提交 rule job

平台：macOS 使用 local；Linux/HPC login 或已有 compute allocation 都由当前 shell
作为 Snakemake controller，并使用 Slurm executor 提交 rule jobs。

初始化: run_pipeline.sh --init-project
编辑 config.yaml 的 pipeline_mode 选择 cabernet（默认）、DD-MET3 或 DD-MET5。
TXT
}

MODE=run
while (($#)); do
  case "$1" in
    --init-project) [[ "$MODE" == run ]] || { echo "ERROR: maintenance flags cannot be combined" >&2; exit 2; }; MODE=init ;;
    --refresh-manifest) [[ "$MODE" == run ]] || { echo "ERROR: maintenance flags cannot be combined" >&2; exit 2; }; MODE=refresh ;;
    --dry-run|-n) [[ "$MODE" == run ]] || { echo "ERROR: maintenance flags cannot be combined" >&2; exit 2; }; MODE=dryrun ;;
    -h|--help) usage; exit 0 ;;
    *) echo "ERROR: unsupported launcher argument/target: $1" >&2; usage >&2; exit 2 ;;
  esac
  shift
done

rna_darlin_find_project() {
  local dir="$PWD" parent
  while :; do
    [[ -f "$dir/00_config/config.yaml" ]] && { printf '%s\n' "$dir"; return 0; }
    parent="$(dirname "$dir")"; [[ "$parent" != "$dir" ]] || break; dir="$parent"
  done
  return 2
}

unset PYTHONHOME PYTHONSTARTUP PYTHONUSERBASE VIRTUAL_ENV
if [[ "$MODE" == init || "$MODE" == refresh ]]; then
  maintenance_python="$RNA_DARLIN_CONTROL_ENV/bin/python"
  if [[ -x "$maintenance_python" ]]; then
    export PYTHONNOUSERSITE=1
  else
    maintenance_python="$(command -v python3 || command -v python)"
  fi
fi

if [[ "$MODE" == init ]]; then
  "$maintenance_python" -m lemmus init-project --project "$PWD"
  exit $?
fi

PROJECT="$(rna_darlin_find_project)" || { echo "ERROR: cannot find <project>/00_config/config.yaml from current directory upward" >&2; exit 2; }
CONFIG="$PROJECT/00_config/config.yaml"
export RNA_DARLIN_PROJECT_DIR="$PROJECT"

if [[ "$MODE" == refresh ]]; then
  "$maintenance_python" -m lemmus manifest-refresh --project "$PROJECT"
  echo "manifest 已按项目配置刷新"
  exit 0
fi

rna_darlin_check_env || { echo "ERROR: managed environment incomplete; run core/doctor.sh conda" >&2; exit 127; }
CONTROL_ENV="$RNA_DARLIN_CONTROL_ENV"; RULE_ENV="$RNA_DARLIN_RULE_ENV"
PYTHON="$CONTROL_ENV/bin/python"; SNAKEMAKE="$CONTROL_ENV/bin/snakemake"
export PYTHONNOUSERSITE=1
# Check the exporter before eval: eval of empty stdout would hide its failure.
CONFIG_SCALARS="$("$PYTHON" -m lemmus config-scalars --config "$CONFIG")" || exit $?
eval "$CONFIG_SCALARS"
export PATH="$RULE_ENV/bin:$RULE_ENV/lib/jvm/bin:$CONTROL_ENV/bin:$PATH"
PLATFORM="$(uname -s)"
# Keep this array nonempty: macOS Bash 3.2 treats empty arrays as unset under -u.
LOCAL_ARGS=(--executor local --cores "$RNA_CORES")
if [[ "$PIPELINE_MODE" == DD-MET[35] ]]; then
  if [[ "$PLATFORM" == Darwin ]]; then
    if ((RNA_MEM_MB < DROPLET_PREPROCESS_MEM_MB)); then
      echo "ERROR: macOS Droplet RNA.mem_mb=$RNA_MEM_MB is below the fixed preprocessing request of $DROPLET_PREPROCESS_MEM_MB" >&2
      exit 2
    fi
    LOCAL_ARGS+=(--resources "mem_mb=$RNA_MEM_MB")
  fi
  rna_darlin_check_calling_env || { echo "ERROR: $PIPELINE_MODE requires core/doctor.sh calling" >&2; exit 127; }
fi

rna_darlin_native_quantifier check || { echo "ERROR: RNA quantifier requires login-node preparation: bash core/doctor.sh conda" >&2; exit 127; }

export RNA_DARLIN_CONFIG="$CONFIG" RNA_DARLIN_PROJECT_DIR="$PROJECT" RNA_DARLIN_RULE_ENV="$RULE_ENV"
[[ ! -L "$PROJECT/05_tmp" ]] || { echo "ERROR: 05_tmp must be a real directory" >&2; exit 2; }
export TMPDIR="$PROJECT/05_tmp" TMP="$PROJECT/05_tmp" TEMP="$PROJECT/05_tmp" TEMPDIR="$PROJECT/05_tmp"
TMP_LITERAL="$("$RULE_ENV/bin/python" -c 'import sys; print(repr(sys.argv[1]))' "$TMPDIR")"
LOCAL_ARGS+=(--default-resources "tmpdir=$TMP_LITERAL")
export XDG_CACHE_HOME="$PROJECT/05_tmp/xdg_cache" MPLCONFIGDIR="$PROJECT/05_tmp/matplotlib"
mkdir -p "$XDG_CACHE_HOME" "$MPLCONFIGDIR" "$PROJECT/04_logs/controller" "$PROJECT/04_logs/slurm"

# 每个 controller 独占配置；第二个 controller 不能在 Snakemake 加锁前改写在途作业缓存。
ALEVIN_FRY_HOME="$(mktemp -d "$PROJECT/05_tmp/simpleaf_home.XXXXXXXX")"
export ALEVIN_FRY_HOME
trap 'status=$?; rm -rf -- "$ALEVIN_FRY_HOME" || echo "WARNING: failed to clean Simpleaf home: $ALEVIN_FRY_HOME" >&2; exit "$status"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
rna_darlin_prepare_simpleaf_home "$ALEVIN_FRY_HOME" "$RULE_ENV"

COMMON=(--keep-going --keep-incomplete --retries 1 --rerun-incomplete --rerun-triggers mtime input params code software-env --show-failed-logs --latency-wait "$LATENCY" --configfile "$CONFIG")
cd "$PROJECT"
if [[ "$MODE" == dryrun ]]; then
  export RNA_DARLIN_EXECUTOR=local
  "$SNAKEMAKE" --snakefile "$RNA_DARLIN_PIPELINE_ROOT/core/Snakefile" "${LOCAL_ARGS[@]}" "${COMMON[@]}" --dry-run
  return
fi

RUN_ID="$(date -u +%Y%m%dT%H%M%SZ)-$$"; LOG="$PROJECT/04_logs/controller/$RUN_ID.log"
echo "INFO: Lemmus 开始；协议：${PIPELINE_MODE}；项目：${PROJECT}"
echo "INFO: 配置：${CONFIG}；RNA CPU：${RNA_CORES}；RNA 内存预算：${RNA_MEM_MB} MiB"
case "$PLATFORM" in
  Darwin)
    export RNA_DARLIN_EXECUTOR=local
    echo "运行模式: macOS/local; controller log=$LOG"
    "$SNAKEMAKE" --snakefile "$RNA_DARLIN_PIPELINE_ROOT/core/Snakefile" "${LOCAL_ARGS[@]}" "${COMMON[@]}" 2>&1 | tee "$LOG"
    ;;
  Linux)
    command -v sbatch >/dev/null 2>&1 || { echo "ERROR: Linux/HPC requires sbatch for the Slurm executor" >&2; exit 127; }
    export RNA_DARLIN_EXECUTOR=slurm
    if [[ -n "${SLURM_JOB_ID:-}" ]]; then echo "运行模式: Linux/HPC compute allocation controller; log=$LOG"; else echo "运行模式: Linux/HPC login controller; log=$LOG"; fi
    "$SNAKEMAKE" --snakefile "$RNA_DARLIN_PIPELINE_ROOT/core/Snakefile" \
      --executor slurm --scheduler greedy --jobs "$JOBS" --local-cores "$LOCAL_CORES" \
      --max-jobs-per-timespan 30/1s --max-status-checks-per-second 5 \
      --default-resources "tmpdir=$TMP_LITERAL" "slurm_partition=$PARTITION" \
      --slurm-logdir "$PROJECT/04_logs/slurm" --slurm-delete-logfiles-older-than 0 --slurm-qos "$QOS" \
      "${COMMON[@]}" 2>&1 | tee "$LOG"
    ;;
  *) echo "ERROR: unsupported platform: $PLATFORM" >&2; exit 2 ;;
esac
}

# 调用和退出属于同一解析单元，运行期间更新源码后不再读取旧脚本尾部。
rna_darlin_main "$@"; exit "$?"
