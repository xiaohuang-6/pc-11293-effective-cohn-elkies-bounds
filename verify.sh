#!/bin/sh
set -eu
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
python3 "$DIR/verify.py" > "$DIR/check_output.txt"
cat "$DIR/check_output.txt"
