#!/usr/bin/env bash
set -euo pipefail

cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
git pull
flatpak-builder --user --install --force-clean build-flatpak \
    flatpak/io.github._0xLiam0920.AetherionSuite.json
flatpak run io.github._0xLiam0920.AetherionSuite


# For lazy people who don't wanna type everything line by line (me fr)

# also fun fact the "force-clean" option is actually required to get the latest changes to be reflected in the build, otherwise it just reuses the old build artifacts 
# and doesn't actually update anything. so it's not just for cleanliness, it's actually necessary for development. --- IGNORE ---