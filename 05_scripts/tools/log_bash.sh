#!/usr/bin/env bash
set -euo pipefail

# This script is called from bash scripts that generate figures for logging.

# usage: log_figure "/abs/path/to/figure.png" "/abs/path/to/script.sh" "extra notes ..."

log_figure() {
  set -euo pipefail
  local fig="$1"; local script="$2"; local note="${3:-}"
  local log="${fig%.*}.log"
  local proj="${PROJECT_ROOT:-$(git rev-parse --show-toplevel 2>/dev/null || pwd)}"
  local gitroot="$(git -C "$proj" rev-parse --show-toplevel 2>/dev/null || echo "NA")"
  local gitcommit="$(git -C "$proj" describe --always --dirty --tags 2>/dev/null || echo "NA")"
  local gbranch="$(git -C "$proj" rev-parse --abbrev-ref HEAD 2>/dev/null || echo "NA")"
  local envname="${CONDA_DEFAULT_ENV:-NA}"
  local host="$(hostname -s 2>/dev/null || scutil --get ComputerName 2>/dev/null || echo Mac)"
  {
    echo "figure_path: $fig"
    [ -f "$fig" ] && shasum -a 256 "$fig" | awk '{print "figure_sha256: "$1}'
    echo "generated_at: $(date -u +'%Y-%m-%dT%H:%M:%SZ')"
    echo "user: ${USER:-NA}"
    echo "host: $host"
    echo "os: $(uname -srv)"
    echo "cpu: $(sysctl -n machdep.cpu.brand_string 2>/dev/null || echo NA)"
    echo "project_root: $proj"
    echo "script_path: $(realpath "$script" 2>/dev/null || echo "$script")"
    echo "git_root: $gitroot"
    echo "git_branch: $gbranch"
    echo "git_commit: $gitcommit"
    echo "conda_env: $envname"
    echo "python: $(command -v python || echo NA) | $([ -x "$(command -v python)" ] && python -V 2>&1)"
    echo "R: $(command -v R || echo NA) | $([ -x "$(command -v R)" ] && R --version | head -1)"
    echo "notes: ${note}"
  } > "$log"
  echo "wrote $log"
}


# Example after you create a figure:
# FIG="$PROJECT_ROOT/04_figures/example.plot.png"
# log_figure "$FIG" "$PROJECT_ROOT/06_analysis/make_plot.sh" "binSize=50, norm=RPKM, sacCer3"
