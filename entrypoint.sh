#!/usr/bin/env bash
#
# Container entrypoint for ECH2O-SPAC.
#
#   docker compose up                     -> runs ech2o /data/config.ini
#   docker compose run --rm ech2o my.ini  -> runs ech2o /data/my.ini
#   docker compose run --rm ech2o -g /data/template.ini
#                                         -> writes a fresh config template
#
set -euo pipefail

# Pass flag-style invocations (e.g. "-g <file>") straight through to ech2o.
if [ "${1:-}" != "${1#-}" ]; then
    exec ech2o "$@"
fi

CONFIG="${1:-/data/config.ini}"

if [ ! -f "$CONFIG" ]; then
    echo "ERROR: config file not found: $CONFIG" >&2
    echo "Mount your data directory to /data and place a config.ini there," >&2
    echo "or pass a config path, e.g.:  docker compose run --rm ech2o /data/other.ini" >&2
    exit 1
fi

# ech2o aborts if the Output_Folder does not already exist. Create the standard
# results folder defensively so a first run on fresh data does not fail.
mkdir -p /data/Results

echo ">> ech2o starting  (config: $CONFIG, OMP_NUM_THREADS=${OMP_NUM_THREADS:-unset})"
exec ech2o "$CONFIG"
