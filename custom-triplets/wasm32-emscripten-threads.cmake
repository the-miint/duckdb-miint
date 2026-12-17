# Overrides extension-ci-tools/toolchains/wasm32-emscripten-threads.cmake, the
# triplet extension-ci-tools builds wasm_threads with: vcpkg.json lists
# ./custom-triplets before that directory, and a manifest's overlay-triplets come
# before VCPKG_OVERLAY_TRIPLETS, which CI sets to it. Like that triplet, it builds
# every dependency with -pthread, through the same toolchain wrapper: wasm_threads
# links with shared memory, which every linked object must allow.
set(VCPKG_ENV_PASSTHROUGH_UNTRACKED EMSCRIPTEN_ROOT EMSDK PATH)

if(NOT DEFINED ENV{EMSCRIPTEN_ROOT})
   find_path(EMSCRIPTEN_ROOT "emcc")
else()
   set(EMSCRIPTEN_ROOT "$ENV{EMSCRIPTEN_ROOT}")
endif()

if(NOT EMSCRIPTEN_ROOT)
   if(NOT DEFINED ENV{EMSDK})
      message(FATAL_ERROR "The emcc compiler not found in PATH")
   endif()
   set(EMSCRIPTEN_ROOT "$ENV{EMSDK}/upstream/emscripten")
endif()

if(NOT EXISTS "${EMSCRIPTEN_ROOT}/cmake/Modules/Platform/Emscripten.cmake")
   message(FATAL_ERROR "Emscripten.cmake toolchain file not found")
endif()

set(VCPKG_TARGET_ARCHITECTURE wasm32)
set(VCPKG_CRT_LINKAGE dynamic)
set(VCPKG_LIBRARY_LINKAGE static)
set(VCPKG_CMAKE_SYSTEM_NAME Emscripten)
set(VCPKG_CHAINLOAD_TOOLCHAIN_FILE
    "${CMAKE_CURRENT_LIST_DIR}/../extension-ci-tools/toolchains/scripts/emscripten-threads.cmake")

# HDF5 as in wasm32-emscripten.cmake, which says why: FE_INVALID, -fPIC and
# -fwasm-exceptions, which miint's CMakeLists.txt adds to wasm_threads' C++ too.
# These flags replace the wrapper's, so -pthread is repeated.
if(PORT STREQUAL "hdf5")
  set(VCPKG_CMAKE_CONFIGURE_OPTIONS "-DCMAKE_C_FLAGS=-DFE_INVALID=0 -fPIC -pthread"
                                    "-DCMAKE_CXX_FLAGS=-DFE_INVALID=0 -fPIC -pthread -fwasm-exceptions")
endif()
