#!/bin/bash
# Docker runner for BGC-QDR pipeline
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
COMPOSE_FILE="$SCRIPT_DIR/docker-compose.yml"

cd "$ROOT_DIR"

if ! docker info > /dev/null 2>&1; then
    echo "Docker is not running. Start Docker and try again."
    exit 1
fi

MODE="${1:-pipeline}"

if docker compose version > /dev/null 2>&1; then
    DC=(docker compose -f "$COMPOSE_FILE")
else
    DC=(docker-compose -f "$COMPOSE_FILE")
fi

case "$MODE" in
    pipeline|bgcqdr)
        echo "Building and running BGC-QDR pipeline in Docker..."
        "${DC[@]}" build bgc-qdr
        "${DC[@]}" run --rm bgc-qdr
        ;;
    deepbgc)
        "${DC[@]}" build deepbgc
        "${DC[@]}" run --rm deepbgc
        ;;
    antismash)
        "${DC[@]}" run --rm antismash
        ;;
    build)
        "${DC[@]}" build bgc-qdr
        ;;
    shell)
        "${DC[@]}" build bgc-qdr
        "${DC[@]}" run --rm --entrypoint bash bgc-qdr
        ;;
    clean)
        "${DC[@]}" down --rmi local -v
        ;;
    *)
        echo "Usage: $0 {pipeline|bgcqdr|deepbgc|antismash|build|shell|clean}"
        exit 1
        ;;
esac
