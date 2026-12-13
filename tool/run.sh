#!/bin/sh
set -eu
TOOL_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$TOOL_DIR/lantern" ]; then
    "$TOOL_DIR/build.sh"
fi
exec "$TOOL_DIR/lantern" "$@"
