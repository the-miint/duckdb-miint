#!/usr/bin/env bash
# Build the miint WASM extension locally and verify it has no unresolved symbols.
#
# Prerequisites:
#   - emscripten (emsdk) installed and activated
#   - VCPKG_TOOLCHAIN_PATH set (or vcpkg/ symlink in repo root)
#   - rustup: the build installs the pinned toolchain, its wasm32-unknown-emscripten
#     target and, for wasm_eh and wasm_threads, its rust-src component
#   - Node.js (for import verification)
#
# Usage:
#   ./scripts/build_wasm.sh              # Build + verify wasm_eh (default)
#   ./scripts/build_wasm.sh --build-only # Build without verification
#   ./scripts/build_wasm.sh --all        # Build all three WASM variants
#   ./scripts/build_wasm.sh --clean      # Clean WASM build and ext/ artifacts, then rebuild
#
# The CI builds wasm_eh for shell.duckdb.org, so that's the default target.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"

VERIFY=true
ALL_TARGETS=false
TARGET="wasm_eh"
CLEAN=false

for arg in "$@"; do
    case "$arg" in
        --build-only) VERIFY=false ;;
        --all)        ALL_TARGETS=true ;;
        --mvp)        TARGET="wasm_mvp" ;;
        --eh)         TARGET="wasm_eh" ;;
        --threads)    TARGET="wasm_threads" ;;
        --clean)      CLEAN=true ;;
        -h|--help)
            echo "Usage: $0 [--build-only] [--all] [--mvp|--eh|--threads] [--clean]"
            echo ""
            echo "  Default: build wasm_eh and verify no unresolved library imports."
            echo ""
            echo "  --build-only  Skip import verification after building"
            echo "  --all         Build all three WASM variants (mvp, eh, threads)"
            echo "  --mvp/--eh/--threads  Build a specific variant (default: eh)"
            echo "  --clean       Remove WASM build dir and ext/ artifacts before building"
            exit 0
            ;;
        *) echo "Unknown argument: $arg"; exit 1 ;;
    esac
done

# Check prerequisites
if ! command -v emcc &>/dev/null; then
    echo "ERROR: emcc not found. Install and activate emsdk first."
    echo "  git clone https://github.com/emscripten-core/emsdk.git"
    echo "  cd emsdk && ./emsdk install latest && ./emsdk activate latest && source emsdk_env.sh"
    exit 1
fi

if [ -z "${VCPKG_TOOLCHAIN_PATH:-}" ]; then
    if [ -d "$REPO_DIR/vcpkg" ]; then
        export VCPKG_TOOLCHAIN_PATH="$REPO_DIR/vcpkg/scripts/buildsystems/vcpkg.cmake"
        echo "Auto-detected VCPKG_TOOLCHAIN_PATH=$VCPKG_TOOLCHAIN_PATH"
    else
        echo "ERROR: VCPKG_TOOLCHAIN_PATH not set and no vcpkg/ directory found."
        exit 1
    fi
fi

# vcpkg triplets, as extension-ci-tools' config/distribution_matrix.json gives
# them: wasm32-emscripten, and for wasm_threads wasm32-emscripten-threads, which
# builds the dependencies with -pthread, since wasm_threads links with shared
# memory. vcpkg.json's overlay-triplets provide both. The Makefile hands
# VCPKG_TARGET_TRIPLET to CMake; one set by the caller applies to every target.
CALLER_TRIPLET="${VCPKG_TARGET_TRIPLET:-}"

# DuckDB 2.0 takes its version from DUCKDB_VERSION whenever CMake configures. Without it the
# build is a development version, the extension's metadata names the DuckDB commit instead of
# the release, and duckdb-wasm refuses to load it (test_wasm_browser.sh fails at LOAD, though
# the build and the import check pass). So it defaults to the version CI builds, the one
# scripts/check-duckdb-version.sh treats as canonical; test_wasm_browser.sh tests against it too.
# Before a DuckDB release is tagged there is none (the script's pre-release mode): DUCKDB_VERSION
# stays unset, and the build is the duckdb submodule's development version. CI then passes the
# submodule's commit as duckdb_version, which this script does not.
if [ -z "${DUCKDB_VERSION:-}" ]; then
    DUCKDB_VERSION="$("$REPO_DIR/scripts/check-duckdb-version.sh" --print)"
fi
if [ -n "$DUCKDB_VERSION" ]; then
    export DUCKDB_VERSION
else
    unset DUCKDB_VERSION
fi

if ! rustup target list --installed 2>/dev/null | grep -q wasm32-unknown-emscripten; then
    echo "Installing Rust wasm32-unknown-emscripten target..."
    rustup target add wasm32-unknown-emscripten
fi

EMCC_VERSION=$(emcc --version 2>&1 | head -1 | grep -oP '\d+\.\d+\.\d+' || echo "unknown")
echo "=== WASM build (emcc $EMCC_VERSION, DuckDB ${DUCKDB_VERSION:-development version}) ==="
echo "    CI uses emsdk 6.0.9"
echo ""

cd "$REPO_DIR"

if $CLEAN; then
    echo "Cleaning WASM build artifacts..."
    for t in wasm_mvp wasm_eh wasm_threads; do
        rm -rf "build/$t"
    done
    # External libs build in-source; clean their objects so they rebuild with correct flags
    make -C ext/minimap2 clean 2>/dev/null || true
    make -C ext/WFA2-lib clean 2>/dev/null || true
    make -C ext/htslib-1.22.1 clean 2>/dev/null || true
    make -C ext/mafft/core clean 2>/dev/null || true
    echo ""
fi

if $ALL_TARGETS; then
    TARGETS="wasm_mvp wasm_eh wasm_threads"
else
    TARGETS="$TARGET"
fi

BUILD_OK=true
for t in $TARGETS; do
    echo "--- Building $t ---"
    mkdir -p "build"
    TRIPLET="${CALLER_TRIPLET:-wasm32-emscripten}"
    if [ -z "$CALLER_TRIPLET" ] && [ "$t" = "wasm_threads" ]; then
        TRIPLET="wasm32-emscripten-threads"
    fi
    echo "    vcpkg triplet: $TRIPLET"
    if ! VCPKG_TARGET_TRIPLET="$TRIPLET" make "$t" 2>&1 | tee "build/${t}_build.log"; then
        echo ""
        echo "ERROR: Build failed for $t. Check build/${t}_build.log"
        BUILD_OK=false
        continue
    fi
    WASM_FILE=$(find "build/$t" -name "miint.duckdb_extension.wasm" 2>/dev/null | head -1)
    if [ -z "$WASM_FILE" ]; then
        echo "ERROR: miint.duckdb_extension.wasm not found after building $t"
        BUILD_OK=false
        continue
    fi
    SIZE=$(du -h "$WASM_FILE" | cut -f1)
    echo "SUCCESS: $WASM_FILE ($SIZE)"
    echo ""
done

if ! $BUILD_OK; then
    echo "FAILED: One or more WASM builds failed."
    exit 1
fi

if $VERIFY; then
    echo "=== Verifying WASM extension imports ==="
    echo ""

    if ! command -v node &>/dev/null; then
        echo "WARNING: Node.js not found, skipping import verification."
        echo "Install Node.js to enable WASM import checking."
        exit 0
    fi

    VERIFY_OK=true
    for t in $TARGETS; do
        WASM_FILE=$(find "build/$t" -name "miint.duckdb_extension.wasm" 2>/dev/null | head -1)
        if [ -z "$WASM_FILE" ]; then
            continue
        fi

        echo "--- Checking $t: $WASM_FILE ---"

        # A build with wasm-native exceptions (MIINT_WASM_NATIVE_EH, recorded by
        # cmake/deps/rust_glue.cmake) must not import Emscripten's JS exception helpers;
        # docs/internals/embedded-tools.md, "Emscripten exceptions", says why.
        CACHE="build/$t/CMakeCache.txt"
        NATIVE_EH=$(sed -n 's/^MIINT_WASM_NATIVE_EH:INTERNAL=//p' "$CACHE" 2>/dev/null || true)
        case "$NATIVE_EH" in
            ON)  NATIVE_EH=true ;;
            OFF)
                NATIVE_EH=false
                if [ "$t" = "wasm_eh" ] || [ "$t" = "wasm_threads" ]; then
                    echo "  FAIL: $CACHE records MIINT_WASM_NATIVE_EH=OFF, but $t must be built"
                    echo "  with wasm-native exceptions."
                    VERIFY_OK=false
                    echo ""
                    continue
                fi
                ;;
            *)
                echo "  FAIL: $CACHE does not record MIINT_WASM_NATIVE_EH, so the exception"
                echo "  check cannot run. Rebuild with this script to reconfigure."
                VERIFY_OK=false
                echo ""
                continue
                ;;
        esac

        # Use Node.js to compile the WASM module and inspect imports/exports.
        #
        # In PIC WASM side modules, library symbols appear as both:
        #   - GOT.func.X / GOT.mem.X imports (PIC mechanism, resolved at load time)
        #   - Direct exports of X (the actual symbol definition)
        #
        # A GOT import WITH a matching export is correct (self-resolved PIC).
        # A GOT import WITHOUT a matching export means the symbol wasn't linked.
        # A direct env import of a library symbol means it wasn't linked at all.
        RESULT=$(node -e "
            const fs = require('fs');
            const buf = fs.readFileSync('$WASM_FILE');
            WebAssembly.compile(buf).then(mod => {
                const imports = WebAssembly.Module.imports(mod);
                const exports = WebAssembly.Module.exports(mod);
                const exportNames = new Set(exports.map(e => e.name));

                // Patterns for symbols that must be statically linked into the extension
                const libPatterns = [
                    /^gz(close|open|d?open|read|write|gets|puts|eof|rewind|seek|tell|flush)/,
                    /^(deflate|inflate|compress|uncompress|adler32|crc32)/,
                    /^hts_/,  /^sam_/,  /^bam_/,  /^bcf_/,  /^bgzf_/,
                    /^mm_/,  /^mm2_/,
                    /^wavefront/,
                    /^XML_/,
                    /^rype_/,
                    /^st3_/,
                    /^esl_/,  /^p7_/,
                ];
                const isLib = name => libPatterns.some(p => p.test(name));

                // Check 1: Direct (env) imports of library symbols = not linked at all
                const badDirect = imports.filter(i => i.module === 'env' && isLib(i.name));

                // Check 2: GOT imports without matching exports = linked but not exported
                const gotImports = imports.filter(i =>
                    (i.module === 'GOT.func' || i.module === 'GOT.mem') && isLib(i.name)
                );
                const badGot = gotImports.filter(i => !exportNames.has(i.name));

                // Check 3: Extension init function must be exported
                const hasInit = exportNames.has('miint_duckdb_cpp_init');

                // Check 4: no JS exception-handling helpers in a wasm-native EH build
                const jsEh = $NATIVE_EH ? imports.filter(i => i.module === 'env' &&
                    /^(invoke_|__cxa_find_matching_catch|__resumeException$)/.test(i.name)) : [];

                const problems = [];
                if (!hasInit) problems.push('Missing miint_duckdb_cpp_init export');
                badDirect.forEach(i => problems.push('Unlinked: env.' + i.name));
                badGot.forEach(i => problems.push('GOT without export: ' + i.module + '.' + i.name));
                if (jsEh.length > 0) {
                    problems.push(jsEh.length + ' JS exception-handling imports in a wasm-native EH build, e.g. ' +
                        jsEh.slice(0, 5).map(i => i.name).join(', '));
                }

                if (problems.length > 0) {
                    console.log('FAIL');
                    problems.forEach(p => console.log('  ' + p));
                } else {
                    const resolvedGot = gotImports.length - badGot.length;
                    console.log('OK');
                    console.log('  Imports: ' + imports.length + ' total, ' + gotImports.length + ' library GOT (all self-resolved)');
                    console.log('  Exports: ' + exports.length + ' total, miint_duckdb_cpp_init present');
                    if ($NATIVE_EH) console.log('  Exceptions: wasm-native, no JS exception-handling imports');
                }

                // For information, not a check: Rust functions a loader built without
                // WASM_BIGINT would mis-link when used as function pointers; the v2
                // runtimes are not built that way (docs/internals/embedded-tools.md,
                // \"Runtimes built without WASM_BIGINT\"). An orig\$X export whose X
                // contains a '\$', with X also imported as GOT.func.X.
                const gotFunc = new Set(imports.filter(i => i.module === 'GOT.func').map(i => i.name));
                const truncated = exports.map(e => e.name).filter(n => n.startsWith('orig\$'))
                    .map(n => n.slice(5)).filter(x => x.includes('\$') && gotFunc.has(x));
                console.log('  Function pointers the loader truncates at \$ (information): ' + truncated.length);
                truncated.forEach(x => console.log('    ' + x));
            }).catch(err => {
                console.log('COMPILE_ERROR ' + err.message);
            });
        " 2>&1)

        STATUS=$(echo "$RESULT" | head -1)
        case "$STATUS" in
            OK)
                echo "  PASS"
                echo "$RESULT" | tail -n+2
                ;;
            FAIL)
                echo "  FAIL:"
                echo "$RESULT" | tail -n+2
                VERIFY_OK=false
                ;;
            COMPILE_ERROR*)
                echo "  FAIL: WebAssembly.compile error: $(echo "$STATUS" | cut -d' ' -f2-)"
                VERIFY_OK=false
                ;;
            *)
                echo "  FAIL: Unexpected output: $RESULT"
                VERIFY_OK=false
                ;;
        esac
        echo ""
    done

    if ! $VERIFY_OK; then
        echo "FAILED: Import verification found issues."
        exit 1
    fi

    echo "=== All checks passed ==="
fi

echo "Done."
