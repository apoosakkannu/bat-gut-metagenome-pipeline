#!/usr/bin/env bash
# Print the number of files (inodes) still free under the project's scratch quota, for the redo's file guard
# (scripts/csc/run_refine_task.sh, submit_redo.sh). Exits non-zero, printing nothing on stdout, when it cannot tell.
#   REDO_FREE_FILES_CMD: a command that prints the number instead (e.g. a parser of `csc-workspaces quota`)
#   otherwise: Lustre project quota of the repository's folder (`lfs project -d`, `lfs quota -q -p`), free = hard
#   limit (else soft limit) - files used
set -uo pipefail
source "$(dirname "$0")/common.sh"
if [ -n "${REDO_FREE_FILES_CMD:-}" ]; then
  n=$(bash -c "$REDO_FREE_FILES_CMD" 2>/dev/null | tr -d '[:space:],')
  [[ $n =~ ^[0-9]+$ ]] && { echo "$n"; exit 0; }
  echo "REDO_FREE_FILES_CMD printed no number" >&2; exit 1
fi
command -v lfs > /dev/null || { echo "no lfs command" >&2; exit 1; }
id=$(lfs project -d "$TOP" 2>/dev/null | awk '{print $1; exit}')
[[ $id =~ ^[0-9]+$ ]] && [ "$id" -gt 0 ] || { echo "no Lustre project id on $TOP" >&2; exit 1; }
mnt=$(df --output=target "$TOP" | tail -1)
# lfs quota -q: filesystem kbytes quota limit grace files quota limit grace (the filesystem name may be on its own line)
line=$(lfs quota -q -p "$id" "$mnt" 2>/dev/null | tr -s ' \n' ' ' | sed 's/^ //')
read -r -a f <<< "$line"
[ ${#f[@]} -ge 8 ] || { echo "could not read lfs quota -p $id $mnt: '$line'" >&2; exit 1; }
used=${f[5]//\*/}; soft=${f[6]}; hard=${f[7]}
lim=$hard; [ "$lim" = 0 ] && lim=$soft
[[ $used =~ ^[0-9]+$ && $lim =~ ^[0-9]+$ ]] && [ "$lim" -gt 0 ] || { echo "no file limit in '$line'" >&2; exit 1; }
echo $((lim - used))
