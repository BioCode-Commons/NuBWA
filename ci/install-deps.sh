#!/usr/bin/env bash
# Installs the build and test dependencies for the CI jobs. Usage: ci/install-deps.sh DISTRO [COMPILER]
# DISTRO: ubuntu, debian or rocky. COMPILER: a package name such as gcc-14 or clang (default: the distro's g++).
set -euo pipefail
distro=$1 compiler=${2:-}
case $distro in
    ubuntu|debian)
        export DEBIAN_FRONTEND=noninteractive
        apt-get update -q
        apt-get install -y -q --no-install-recommends build-essential make python3 zlib1g-dev libjemalloc-dev \
            libdeflate-dev libhts-dev samtools ca-certificates git util-linux procps gawk mawk busybox file diffutils
        case $compiler in
            '') ;;
            clang*) apt-get install -y -q --no-install-recommends "$compiler" ;;
            *) apt-get install -y -q --no-install-recommends "$compiler" "g++-${compiler#gcc-}" ;;
        esac
        ;;
    rocky)
        dnf install -y -q dnf-plugins-core epel-release
        dnf config-manager --set-enabled crb 2> /dev/null || dnf config-manager --set-enabled powertools
        dnf install -y -q gcc gcc-c++ make python3 zlib-devel jemalloc-devel libdeflate-devel git util-linux \
            procps-ng gawk which file findutils diffutils
        # The tests need Python 3.9 or newer; Rocky Linux 8's python3 is 3.6.
        if ! python3 -c 'import sys; sys.exit(sys.version_info < (3, 9))'; then
            dnf install -y -q python39
            alternatives --set python3 /usr/bin/python3.9
        fi
        # HTSlib and samtools are not in every EPEL release; the build turns the sorter off without them.
        dnf install -y -q htslib-devel samtools || echo "htslib or samtools not available: WITH_SORT will be off"
        ;;
    *) echo "unknown distro $distro" >&2; exit 2 ;;
esac
