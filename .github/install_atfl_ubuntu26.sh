#!/usr/bin/env bash
set -euo pipefail

sudo apt-get update || true
sudo apt-get install -y ca-certificates curl environment-modules

source /etc/os-release
if [[ "${VERSION_CODENAME:-}" != "resolute" ]]; then
    echo "Expected Ubuntu 26.04 (resolute), found ${VERSION_CODENAME:-unknown}." >&2
    exit 1
fi

repo_package=$(mktemp --tmpdir arm-toolchains-repository.XXXXXX.deb)
trap 'rm -f "$repo_package"' EXIT
curl --fail --location --retry 3 \
    "https://developer.arm.com/packages/arm-toolchains/ubuntu/pool/arm-toolchains-repository_2-2~${VERSION_CODENAME}_all.deb" \
    --output "$repo_package"
sudo dpkg -i "$repo_package"
sudo apt-get update
sudo apt-get install -y arm-toolchain-for-linux

if [[ -f /etc/profile.d/modules.sh ]]; then
    source /etc/profile.d/modules.sh
elif [[ -f /usr/share/modules/init/bash ]]; then
    source /usr/share/modules/init/bash
else
    echo "Module initialization script not found." >&2
    exit 1
fi

module use /opt/arm/modulefiles
module load atfl

for tool in armflang armclang armclang++; do
    type "$tool" > /dev/null 2>&1 || {
        echo "$tool not found after the installation." >&2
        exit 1
    }
    "$tool" --version
    command -v "$tool"
done

if [[ -n "${GITHUB_ENV:-}" ]]; then
    env | grep -i 'arm\|atfl\|flang\|clang' >> "$GITHUB_ENV"
fi
