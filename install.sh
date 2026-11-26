#!/usr/bin/env bash

set -Eeuo pipefail

readonly SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
readonly GAPS_REPOSITORY="https://github.com/hongliangduan/GAPS.git"
readonly GAPS_REVISION="c67cba6ca3ef45470bee8bbb2f0c832680c18044"
readonly PEPGLAD_REPOSITORY="https://github.com/THUNLP-MT/PepGLAD.git"
readonly PEPGLAD_REVISION="bad015ca50c312a89482adb5220c3d907f13df5c"
readonly CHECKPOINT_URL="https://github.com/THUNLP-MT/PepGLAD/releases/download/v1.0/checkpoints.zip"
readonly CHECKPOINT_SHA256="a610e079492a1b1ceab213aea3a0ab875846415e16470897bb54850557f462a0"
# The gaps environment has no environment file; this is its only Python pin.
readonly GAPS_PYTHON_VERSION="3.10"

checkpoint_archive=""

cleanup() {
    if [[ -n "${checkpoint_archive}" && -f "${checkpoint_archive}" ]]; then
        rm -f -- "${checkpoint_archive}"
    fi
}
trap cleanup EXIT

die() {
    printf 'Error: %s\n' "$*" >&2
    exit 1
}

require_command() {
    command -v "$1" >/dev/null 2>&1 || die "Required command not found: $1"
}

install_repository() {
    local name="$1"
    local repository="$2"
    local revision="$3"
    local destination="${SCRIPT_DIR}/${name}"
    local installed_revision

    if [[ ! -e "${destination}" ]]; then
        printf 'Installing %s...\n' "${name}"
        git clone --quiet "${repository}" "${destination}"
        git -C "${destination}" checkout --quiet --detach "${revision}"
        return
    fi

    [[ -d "${destination}/.git" ]] ||
        die "${destination} exists but is not a Git repository"

    installed_revision="$(git -C "${destination}" rev-parse HEAD)"
    [[ "${installed_revision}" == "${revision}" ]] ||
        die "${name} is at ${installed_revision}; expected ${revision}. Move or remove ${destination}, then rerun this installer."

    printf 'Using existing %s checkout.\n' "${name}"
}

apply_dependency_patch() {
    local name="$1"
    local patch_file="$2"
    local directory="${SCRIPT_DIR}/${name}"

    [[ -f "${patch_file}" ]] || die "${name} patch not found: ${patch_file}"
    if git -C "${directory}" apply --reverse --check \
        --ignore-space-change "${patch_file}" >/dev/null 2>&1; then
        printf '%s patch is already applied: %s\n' "${name}" "${patch_file}"
    elif git -C "${directory}" apply --check \
        --ignore-space-change "${patch_file}" >/dev/null 2>&1; then
        git -C "${directory}" apply --ignore-space-change "${patch_file}"
        printf 'Applied %s patch: %s\n' "${name}" "${patch_file}"
    else
        die "${name} patch cannot be applied cleanly: ${patch_file}"
    fi
}

download_file() {
    local url="$1"
    local destination="$2"

    if command -v curl >/dev/null 2>&1; then
        curl --fail --location --retry 3 --show-error \
            --output "${destination}" "${url}"
    else
        wget --tries=3 --output-document="${destination}" "${url}"
    fi
}

sha256_digest() {
    local file="$1"
    local digest
    local ignored

    if command -v sha256sum >/dev/null 2>&1; then
        read -r digest ignored < <(sha256sum "${file}")
    else
        read -r digest ignored < <(shasum -a 256 "${file}")
    fi
    printf '%s' "${digest}"
}

install_pepglad_checkpoints() {
    local checkpoints_directory="${SCRIPT_DIR}/PepGLAD/checkpoints"
    local checkpoint
    local actual_checksum
    local missing_checkpoint=false
    local required_checkpoints=(
        codesign.ckpt
        codesign_pepbdb.ckpt
        fixseq.ckpt
        fixseq_pepbdb.ckpt
    )

    for checkpoint in "${required_checkpoints[@]}"; do
        if [[ ! -s "${checkpoints_directory}/${checkpoint}" ]]; then
            missing_checkpoint=true
            break
        fi
    done

    if [[ "${missing_checkpoint}" == false ]]; then
        printf 'PepGLAD checkpoints are already installed.\n'
        return
    fi

    printf 'Downloading PepGLAD v1.0 checkpoints...\n'
    checkpoint_archive="$(mktemp /tmp/allopep-checkpoints.XXXXXX.zip)"
    download_file "${CHECKPOINT_URL}" "${checkpoint_archive}"

    actual_checksum="$(sha256_digest "${checkpoint_archive}")"
    [[ "${actual_checksum}" == "${CHECKPOINT_SHA256}" ]] ||
        die "PepGLAD checkpoint checksum mismatch (got ${actual_checksum})"

    unzip -oq "${checkpoint_archive}" 'checkpoints/*' \
        -d "${SCRIPT_DIR}/PepGLAD"

    for checkpoint in "${required_checkpoints[@]}"; do
        [[ -s "${checkpoints_directory}/${checkpoint}" ]] ||
            die "Checkpoint was not extracted: ${checkpoint}"
    done

    rm -f -- "${checkpoint_archive}"
    checkpoint_archive=""
    printf 'Installed PepGLAD checkpoints.\n'
}

environment_exists() {
    local name="$1"
    local environments
    local environment_name
    local ignored

    environments="$(conda env list)" || die 'Could not list Conda environments'
    while read -r environment_name ignored; do
        [[ "${environment_name}" == "${name}" ]] && return 0
    done <<< "${environments}"
    return 1
}

install_environments() {
    # Every channel the gaps specs need, in priority order, so that one solve
    # resolves the PyTorch and NumPy pins together. Splitting this across two
    # solves let the second one re-plan the Torch stack and drop the pins.
    local gaps_channels=(
        --strict-channel-priority --override-channels
        -c pytorch -c nvidia -c conda-forge
    )
    local gaps_specs=(
        "python=${GAPS_PYTHON_VERSION}" pytorch=1.13.1 torchvision=0.14.1
        torchaudio=0.13.1 pytorch-cuda=11.7 pandas scikit-learn tqdm h5py
        gemmi numpy=1.26.4 mkl=2024.0.0
    )

    if environment_exists gaps; then
        printf 'Updating gaps environment...\n'
        conda install -y -n gaps "${gaps_channels[@]}" "${gaps_specs[@]}"
    else
        printf 'Creating gaps environment...\n'
        conda create -y -n gaps "${gaps_channels[@]}" "${gaps_specs[@]}"
    fi

    # PepGLAD/env.yaml is upstream: it lists "defaults" and pins
    # anaconda::libboost, so it keeps conda's flexible channel priority.
    if environment_exists PepGLAD; then
        printf 'Updating PepGLAD environment...\n'
        conda env update -n PepGLAD -f "${SCRIPT_DIR}/PepGLAD/env.yaml"
    else
        printf 'Creating PepGLAD environment...\n'
        conda env create -y -f "${SCRIPT_DIR}/PepGLAD/env.yaml"
    fi
    conda run --no-capture-output -n PepGLAD \
        python -m pip install 'ray[default]==2.51.2'

    # environment.yml declares nodefaults, so strict priority here orders
    # conda-forge, bioconda, and chem_data without mixing in other channels.
    if environment_exists allopep; then
        printf 'Updating allopep environment...\n'
        CONDA_CHANNEL_PRIORITY=strict conda env update -n allopep \
            -f "${SCRIPT_DIR}/environment.yml"
    else
        printf 'Creating allopep environment...\n'
        CONDA_CHANNEL_PRIORITY=strict conda env create -y -n allopep \
            -f "${SCRIPT_DIR}/environment.yml"
    fi
    conda run --no-capture-output -n allopep mmtbx.rebuild_rotarama_cache
}

main() {
    require_command git
    require_command unzip
    require_command conda
    if ! command -v curl >/dev/null 2>&1 &&
        ! command -v wget >/dev/null 2>&1; then
        die 'Required command not found: install curl or wget'
    fi
    if ! command -v sha256sum >/dev/null 2>&1 &&
        ! command -v shasum >/dev/null 2>&1; then
        die 'Required command not found: install sha256sum or shasum'
    fi
    install_repository GAPS "${GAPS_REPOSITORY}" "${GAPS_REVISION}"
    touch "${SCRIPT_DIR}/GAPS/__init__.py"
    apply_dependency_patch GAPS "${SCRIPT_DIR}/patches/GAPS.patch"
    install_repository PepGLAD "${PEPGLAD_REPOSITORY}" "${PEPGLAD_REVISION}"
    apply_dependency_patch PepGLAD "${SCRIPT_DIR}/patches/PepGLAD.patch"
    install_pepglad_checkpoints
    install_environments

    printf 'AlloPep dependencies and environments installed successfully.\n'
}

main "$@"
