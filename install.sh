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
conda_environments=""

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

load_conda_environments() {
    conda_environments="$(conda env list)" ||
        die 'Could not list Conda environments'
}

# Prints the prefix of the environment called "$1", or fails if there is none.
environment_prefix() {
    local name="$1"
    local environment_name=""
    local rest=""

    # Split off only the name, so the rest of the line keeps any spaces that
    # belong to the path.
    while read -r environment_name rest; do
        [[ "${environment_name}" == "${name}" ]] || continue
        # An active or frozen environment prints markers before its path.
        while [[ "${rest}" == [*+][[:space:]]* ]]; do
            rest="${rest:1}"
            rest="${rest#"${rest%%[![:space:]]*}"}"
        done
        printf '%s' "${rest}"
        return 0
    done <<< "${conda_environments}"
    return 1
}

# Prints the major.minor Python version installed in the prefix "$1".
environment_python_version() {
    local prefix="$1"
    local metadata
    local version

    for metadata in "${prefix}"/conda-meta/python-[0-9]*.json; do
        [[ -f "${metadata}" ]] || continue
        version="${metadata##*/python-}"
        version="${version%%-*}"
        printf '%s' "${version%.*}"
        return 0
    done
    return 1
}

# Prints the Python pin declared in the environment file "$1", shortened to at
# most major.minor (python=3.12.4 and python=3.12.* both give 3.12).
declared_python_version() {
    local environment_file="$1"
    local version

    version="$(sed -n \
        's/^[[:space:]]*-[[:space:]]*python==\{0,1\}\([0-9][0-9.]*\).*/\1/p' \
        "${environment_file}" | head -1)"
    [[ "${version}" =~ ^[0-9]+(\.[0-9]+)? ]] ||
        die "Could not read the python pin from ${environment_file}"
    printf '%s' "${BASH_REMATCH[0]}"
}

# An existing environment is only AlloPep's if its Python version matches. A
# name collision with an unrelated environment otherwise reaches the solver as
# an unsatisfiable request against retained packages, which it answers very
# slowly. An environment with no Python at all is treated as an interrupted
# install and left for the update to finish.
require_matching_environment() {
    local name="$1"
    local prefix="$2"
    local expected="$3"
    local actual

    actual="$(environment_python_version "${prefix}")" || return 0
    # A major-only pin such as python=3 accepts any 3.x.
    [[ "${actual}" == "${expected}" || "${actual}" == "${expected}".* ]] &&
        return 0
    die "Conda environment ${name} (${prefix}) has Python ${actual}, but AlloPep expects Python ${expected}; this is most likely an unrelated environment of the same name. Rename it with 'conda rename -n ${name} ${name}-old' or remove it with 'conda env remove -n ${name}', then rerun this installer."
}

install_environments() {
    local allopep_python
    local pepglad_python
    local prefix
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

    load_conda_environments
    allopep_python="$(declared_python_version "${SCRIPT_DIR}/environment.yml")"
    pepglad_python="$(declared_python_version \
        "${SCRIPT_DIR}/PepGLAD/env.yaml")"

    if prefix="$(environment_prefix gaps)"; then
        require_matching_environment gaps "${prefix}" "${GAPS_PYTHON_VERSION}"
        printf 'Updating gaps environment...\n'
        conda install -y -n gaps "${gaps_channels[@]}" "${gaps_specs[@]}"
    else
        printf 'Creating gaps environment...\n'
        conda create -y -n gaps "${gaps_channels[@]}" "${gaps_specs[@]}"
    fi

    # PepGLAD/env.yaml is upstream: it lists "defaults" and pins
    # anaconda::libboost, so it keeps conda's flexible channel priority.
    if prefix="$(environment_prefix PepGLAD)"; then
        require_matching_environment PepGLAD "${prefix}" "${pepglad_python}"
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
    if prefix="$(environment_prefix allopep)"; then
        require_matching_environment allopep "${prefix}" "${allopep_python}"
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
