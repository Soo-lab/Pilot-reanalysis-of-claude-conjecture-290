#!/usr/bin/env bash
# Stage 0: record the machine we run on, so every later result is traceable.
# Writes logs/00_system.log. Safe: reads only, downloads nothing.
set -euo pipefail
LOG="$(dirname "$0")/../logs/00_system.log"
{
  echo "date:      $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "os:        $(uname -srm)"
  echo "cpu:       $(sysctl -n machdep.cpu.brand_string) ($(sysctl -n hw.ncpu) cores)"
  echo "ram_gb:    $(( $(sysctl -n hw.memsize) / 1024 / 1024 / 1024 ))"
  echo "disk_free: $(df -h . | awk 'NR==2{print $4" free of "$2" ("$5" used)"}')"
  echo "conda:     $(conda --version 2>/dev/null || echo missing)"
} | tee "$LOG"
