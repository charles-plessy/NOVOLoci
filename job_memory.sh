#!/bin/bash
# Memory of the Slurm job in which this runs, as its control group (cgroup) counts it: the count to which the memory limit of the job applies.
# MaxRSS (sacct, sstat) is a sample of the memory of the processes, and can stay far below it. Prints usage, peak and limit, then the parts:
# processes (anon, rss), file cache (file, cache), kernel; for cgroup v1 or v2. CGROUP_SELF and CGROUP_ROOT replace /proc/self/cgroup and
# /sys/fs/cgroup in tests.
set -euo pipefail
self=${CGROUP_SELF:-/proc/self/cgroup}
root=${CGROUP_ROOT:-/sys/fs/cgroup}

gib() {  # bytes, or a word such as "max", as GiB
  case $1 in
    *[!0-9]*|'') echo "$1" ;;
    *) awk -v b="$1" 'BEGIN { printf "%.1f GiB", b / 1073741824 }' ;;
  esac
}
show() {  # label, file
  if [ -r "$2" ]; then printf '%-28s %s\n' "$1" "$(gib "$(cat "$2")")"; fi
}

v1=$(awk -F: '$2 ~ /(^|,)memory(,|$)/ { print $3; exit }' "$self")
if [ -n "$v1" ]; then
  d=$root/memory${v1%%/step_*}
  echo "cgroup v1, job folder $d"
  show "usage" "$d/memory.usage_in_bytes"
  show "peak since the job started" "$d/memory.max_usage_in_bytes"
  show "limit" "$d/memory.limit_in_bytes"
  show "kernel memory, peak" "$d/memory.kmem.max_usage_in_bytes"
  if [ -r "$d/memory.failcnt" ]; then printf '%-28s %s\n' "times the limit was hit" "$(cat "$d/memory.failcnt")"; fi
  awk '$1 ~ /^total_(rss|rss_huge|shmem|cache|mapped_file|dirty|writeback|active_file|inactive_file)$/ {
         printf "  %-26s %.1f GiB\n", $1, $2 / 1073741824 }' "$d/memory.stat"
else
  v2=$(awk -F: '$1 == "0" && $2 == "" { print $3; exit }' "$self")
  if [ -z "$v2" ]; then echo "No memory cgroup in $self" >&2; exit 1; fi
  d=$root${v2%%/step_*}
  echo "cgroup v2, job folder $d"
  show "usage" "$d/memory.current"
  show "peak since the job started" "$d/memory.peak"
  show "limit" "$d/memory.max"
  if [ -r "$d/memory.events" ]; then sed 's/^/  memory.events: /' "$d/memory.events"; fi
  awk '$1 ~ /^(anon|file|kernel|shmem|file_dirty|file_writeback|active_file|inactive_file)$/ {
         printf "  %-26s %.1f GiB\n", $1, $2 / 1073741824 }' "$d/memory.stat"
fi
