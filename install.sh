#!/bin/bash
# Install the CONFORMATIONAL package (conformational.x) into a Quantum ESPRESSO tree.
#
#   ./install.sh <QE_ROOT> [--with-xtb=<XTB_BUILD_DIR>] [--with-uma=<PYTHON|ENV_DIR>]
#
#   QE_ROOT        QE >= 7.1 source tree, already configured (optionally --with-environ)
#   --with-xtb=DIR meson build directory of xtb >= 6.7 built with -Dtblite=enabled
#                  and -Ddefault_library=static; links the xtb/tblite libraries
#                  (engine='xtb', GFN1/GFN2-xTB, periodic)
#   --with-uma=PY  python interpreter (or conda/venv directory) where fairchem-core
#                  is installed; enables engine='uma' (python server, FIFOs)
#   --no-check     do not test the python environment given to --with-uma
#
# Without --with-xtb / --with-uma, conformational.x is compiled with the uff and dft
# engines only (dft uses Environ if QE was configured with it).
# Running install.sh again with other options switches the engines (make conf
# recompiles what is needed).
#
# Then:  cd <QE_ROOT> && make conf      ->  <QE_ROOT>/bin/conformational.x
set -e
usage() { sed -n '2,19p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
[ $# -ge 1 ] || usage
HERE=$(cd "$(dirname "$0")" && pwd)
QE=""; XTB=""; UMA=""; CHECK=1
for a in "$@"; do
  case "$a" in
    --with-xtb=*) XTB="${a#*=}" ;;
    --with-uma=*) UMA="${a#*=}" ;;
    --with-uma)   UMA="python3" ;;
    --no-check)   CHECK=0 ;;
    -h|--help)    usage ;;
    -*)           echo "ERROR: unknown option $a"; usage ;;
    *)            if [ -z "$QE" ]; then QE="$a"; elif [ -z "$XTB" ]; then XTB="$a"; else usage; fi ;;
  esac
done
QE=$(cd "$QE" && pwd)
[ -f "$QE/make.inc" ] || { echo "ERROR: $QE/make.inc not found: configure QE first"; exit 1; }

mkdir -p "$QE/CONFORMATIONAL"
for d in src tools data examples Doc; do
  [ -d "$HERE/$d" ] && cp -r "$HERE/$d" "$QE/CONFORMATIONAL/"
done
cp "$HERE/README.md" "$QE/CONFORMATIONAL/" 2>/dev/null || true

# top-level target "make conf"
if ! grep -q "^conf :" "$QE/Makefile"; then
  cat >> "$QE/Makefile" <<'MK'

###########################################################
# conformational.x (CONFORMATIONAL plugin package)
###########################################################
conf : pwlibs
	if test -d CONFORMATIONAL ; then \
	( cd CONFORMATIONAL/src ; $(MAKE) all || exit 1 ) ; fi
MK
fi

DFL=""; MODDIRS=""; LIBS=""; ENG="uff dft"
grep -q "__ENVIRON" "$QE/make.inc" && ENG="uff dft(+Environ)"

# ---- xtb / tblite --------------------------------------------------------
if [ -n "$XTB" ]; then
  [ -d "$XTB" ] || { echo "ERROR: --with-xtb: directory $XTB not found"; exit 1; }
  XTB=$(cd "$XTB" && pwd)
  find "$XTB" -name "libxtb*.a" | grep -q . || \
    { echo "ERROR: no libxtb.a in $XTB (build xtb with meson -Ddefault_library=static)"; exit 1; }
  find "$XTB" -name "libtblite*.a" | grep -q . || \
    { echo "ERROR: no libtblite.a in $XTB (build xtb with -Dtblite=enabled)"; exit 1; }
  MODDIRS=$(find "$XTB" -name "*.mod" -printf '%h\n' | sort -u | sed 's/^/-I/' | tr '\n' ' ')
  # static libraries: xtb first, then tblite and its dependencies
  # filter on the path relative to $XTB (the absolute path may itself contain "test")
  LIBS=$(find "$XTB" -name "lib*.a" -printf '%P\n' | grep -v -e test -e "\.p/" | sed "s#^#$XTB/#" | \
         awk '{n=$0; sub(".*/","",n); p=10; if(n~/libxtb/)p=1; else if(n~/tblite/)p=2; else if(n~/dftd4/)p=3; \
              else if(n~/s-dftd3|dftd3/)p=4; else if(n~/multicharge/)p=5; else if(n~/mstore/)p=6; \
              else if(n~/toml/)p=7; else if(n~/mctc/)p=8; print p" "$0}' | sort -n | cut -d' ' -f2 | tr '\n' ' ')
  echo "$LIBS" | grep -q "libtblite" || \
    { echo "ERROR: no usable libtblite.a/libxtb.a found under $XTB"; exit 1; }
  # OpenMP flag of the compiler QE was configured with (ifx/ifort: -qopenmp)
  QEFC=$(sed -n 's/^MPIF90 *= *//p' "$QE/make.inc" | awk '{print $1}')
  OMPF="-fopenmp"
  if "$QEFC" --version 2>/dev/null | grep -qiE "ifx|ifort|intel"; then OMPF="-qopenmp"; fi
  # xtb built with -Dlapack=mkl: link the threaded MKL layer before QE's BLAS
  XLAPACK=""
  if grep -qs -- "lapack=mkl" "$XTB/meson-logs/meson-log.txt"; then
    if [ "$OMPF" = "-qopenmp" ]; then XLAPACK="-lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -latomic"
    else XLAPACK="-lmkl_gf_lp64 -lmkl_gnu_thread -lmkl_core"; fi
  fi
  LIBS="-Wl,--start-group $LIBS -Wl,--end-group $XLAPACK $OMPF"
  DFL="$DFL -D__XTB"; ENG="$ENG xtb"
fi

# ---- UMA (fairchem) ------------------------------------------------------
PY="python3"
if [ -n "$UMA" ]; then
  if [ -d "$UMA" ]; then PY="$UMA/bin/python"; else PY="$UMA"; fi
  PYX=$(command -v "$PY" || true)
  [ -n "$PYX" ] || { echo "ERROR: --with-uma: python '$PY' not found"; exit 1; }
  PY=$(cd "$(dirname "$PYX")" && pwd)/$(basename "$PYX")
  if [ $CHECK = 1 ]; then
    if ! "$PY" -c "import ase, fairchem.core" 2>/dev/null; then
      echo "ERROR: --with-uma: '$PY' cannot import fairchem.core and ase"
      echo "       install them (pip install fairchem-core) or use --no-check"; exit 1
    fi
    echo "UMA: fairchem-core $("$PY" -c 'import fairchem.core as f; print(f.__version__)' 2>/dev/null) in $PY"
  fi
  DFL="$DFL -D__UMA"; ENG="$ENG uma"
fi

# ---- write make.conf and conf_build.inc ------------------------------------
MKC="$QE/CONFORMATIONAL/make.conf"
NEW=$(mktemp)
{
  echo "# generated by install.sh: optional engines of conformational.x"
  echo "# engines: $ENG"
  echo "CONF_DFLAGS  =$DFL"
  echo "XTB_MODFLAGS = $MODDIRS"
  echo "XTB_LIBS     = $LIBS"
} > "$NEW"
if ! cmp -s "$NEW" "$MKC"; then mv "$NEW" "$MKC"; else rm -f "$NEW"; fi
rm -f "$QE/CONFORMATIONAL/make.xtb"

INC="$QE/CONFORMATIONAL/src/conf_build.inc"
{
  echo "  ! generated by install.sh"
  echo "  CHARACTER(LEN=*), PARAMETER :: uma_python_build = ''//&"
  rest="$PY"
  while [ ${#rest} -gt 60 ]; do echo "       '${rest:0:60}'//&"; rest="${rest:60}"; done
  echo "       '${rest}'"
} > "$INC"

echo "conformational.x engines: $ENG"
[ -z "$XTB" ] && echo "  (xtb not linked: use --with-xtb=<xtb meson build dir> to enable it)"
[ -z "$UMA" ] && echo "  (uma not enabled: use --with-uma=<python with fairchem-core> to enable it)"
echo "Installed in $QE/CONFORMATIONAL.  Now run:  cd $QE && make conf"
