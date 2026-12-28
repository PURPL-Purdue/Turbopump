#!/usr/bin/env bash
set -euo pipefail

ENV_FILE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/environment.yml"
ENV_NAME="turbopump"

if ! command -v conda >/dev/null 2>&1; then
  echo "Error: conda was not found. Initialize/load Conda before running this script." >&2
  exit 1
fi

if [[ ! -f "$ENV_FILE" ]]; then
  echo "Error: environment file not found: $ENV_FILE" >&2
  exit 1
fi

echo "Creating Conda environment '$ENV_NAME' from '$ENV_FILE'..."
conda env create --file "$ENV_FILE"

echo
echo "Environment created."
echo "Activate it with: conda activate $ENV_NAME"
