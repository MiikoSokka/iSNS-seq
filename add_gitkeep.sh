#!/usr/bin/env bash
set -euo pipefail

# Adds .gitkeep empty file to each folder within the git project to preserve and clone the folder structure

PROJECT_ROOT=$(git rev-parse --show-toplevel)

# Add .gitkeep to every subdirectory except .git
find "$PROJECT_ROOT" -type d -not -path "$PROJECT_ROOT/.git/*" \
    -exec touch {}/.gitkeep \;
