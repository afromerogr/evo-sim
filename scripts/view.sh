#!/usr/bin/env bash
# Run a short simulation with snapshots, serve the repo over HTTP and open the 3D viewer.
#
# usage: scripts/view.sh [SEED] [GENERATIONS] [SNAPSHOT_EVERY]
#   defaults: seed 1, 300 generations (the colonization phase), a snapshot every 10 steps.
# env:   UNTIL=fixation to run until one founder's maternal line has taken over (GENERATIONS is then
#        only a cap, default 100000; snapshots thin out over time so the run stays a few hundred files),
#        VIEWER=primer for the Primer-style blob viewer (viewer/primer.html),
#        PORT=8000 (first free port from here is used), NO_SIM=1 to reuse existing snapshots,
#        NO_OPEN=1 to not launch a browser.
# Output goes to output/seed<SEED>-view/. Ctrl-C stops the server.
set -euo pipefail
cd "$(dirname "$0")/.."

SEED="${1:-1}"
EVERY="${3:-10}"
EXTRA=()
if [[ "${UNTIL:-}" == "fixation" ]]; then
  GENS="${2:-100000}"
  EXTRA=(--until fixation --sparse)
  RUN="output/seed${SEED}-fixation"
else
  GENS="${2:-300}"
  RUN="output/seed${SEED}-view"
fi

if [[ "${NO_SIM:-0}" != "1" || ! -f "$RUN/snapshots/index.json" ]]; then
  echo "Simulating seed $SEED for $GENS generations (snapshot every $EVERY steps) -> $RUN"
  cargo run --release --quiet -- --seed "$SEED" --generations "$GENS" --snapshots "$EVERY" --out "$RUN" "${EXTRA[@]}"

fi

PORT="${PORT:-8000}"
while ! python3 -c "import socket,sys; s=socket.socket(); s.bind(('127.0.0.1', int(sys.argv[1])))" "$PORT" 2>/dev/null; do
  PORT=$((PORT + 1))
done

PAGE=""
[[ "${VIEWER:-}" == "primer" ]] && PAGE="primer.html"
URL="http://127.0.0.1:${PORT}/viewer/${PAGE}?run=${RUN}"
python3 -m http.server "$PORT" --bind 127.0.0.1 >/dev/null 2>&1 &
SERVER=$!
trap 'kill "$SERVER" 2>/dev/null' EXIT INT TERM
sleep 0.5

echo "Viewer: $URL"
echo "(Ctrl-C to stop the server)"
if [[ "${NO_OPEN:-0}" != "1" ]]; then
  if command -v xdg-open >/dev/null; then xdg-open "$URL" >/dev/null 2>&1 &
  elif command -v open >/dev/null; then open "$URL"
  fi
fi
wait "$SERVER"
