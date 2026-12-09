#!/bin/sh
# Query compiler capabilities only; no GPU or compilation is required.
# Older toolkits predate --list-gpu-code but advertise targets in --help.
set -eu
compiler=$1
numeric_targets()
{
  tr -cs '[:alnum:]_' '\n' | sed -n 's/^sm_\([0-9][0-9]*\)$/\1/p' | sort -nu
}
targets=$("$compiler" --list-gpu-code 2>/dev/null | numeric_targets)
if [ -z "$targets" ]; then
  targets=$("$compiler" --help 2>/dev/null | numeric_targets)
fi
[ -n "$targets" ] || exit 1
printf '%s\n' "$targets"
