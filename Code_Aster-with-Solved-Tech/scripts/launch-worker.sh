#!/usr/bin/env bash
set -eu
unset LD_PRELOAD
export LD_LIBRARY_PATH="$PANGULU_WORKER_LIBRARY_PATH"
exec "$CA_PANGULU_WORKER" "$@"
