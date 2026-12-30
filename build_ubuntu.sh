#!/bin/bash
# Build the Fortran programs of the wrappers for TORIC, GENRAY and CQL3D on Ubuntu, with
# config/Makefile.config.ubuntu. The libraries must be there, see build_plasma_state.sh.
#   ./build_ubuntu.sh [clean] [DIRECTORY ..]
cd "$( dirname "${BASH_SOURCE[0]}" )" || exit 1
export IPS_MAKE_CONFIG=$PWD/config/Makefile.config.ubuntu
[ "$1" = clean ] && { clean=1; shift; }
[ $# -gt 0 ] || set -- initializers/generic_ps_init initializers/gacode ips-model-epa ips-model-rf ips-genray \
    ips-cql3d toric_cql3d_iterate/ips-toric toric_cql3d_iterate/ips-cql3d torlh_cql3d_iterate
status=0
for d in "$@"; do
    log=$PWD/$d/make.log
    # without the variables and the conda programs (nc-config) of the login shell
    build() { env -i HOME="$HOME" PATH=/usr/bin:/bin IPS_MAKE_CONFIG="$IPS_MAKE_CONFIG" make -C "$d" "$@"; }
    rm -f "$d/make-result"
    [ -n "$clean" ] && build clean > /dev/null 2>&1
    build > "$log" 2>&1 || status=1
    if grep -q FAILURE "$d/make-result" 2>/dev/null || [ ! -s "$d/make-result" ]; then
        status=1; echo "FAILED  $d, see $log"
    else
        echo "ok      $d"
    fi
done
exit $status
