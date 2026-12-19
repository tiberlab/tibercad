#!/bin/sh
# This file is part of tiberCAD.
#
# tiberCAD is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License,
# or (at your option) any later version.
#
# tiberCAD is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with tiberCAD. If not, see <https://www.gnu.org/licenses/>.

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
