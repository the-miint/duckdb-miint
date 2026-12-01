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
set(VCPKG_CHAINLOAD_TOOLCHAIN_FILE "${EMSCRIPTEN_ROOT}/cmake/Modules/Platform/Emscripten.cmake")

# HDF5 1.14 uses FE_INVALID unconditionally (HDFGroup/hdf5#4952);
# Emscripten's fenv.h omits it, so HDF5's float-to-integer conversions do not detect
# overflow here. Its objects are linked into the extension's side module, which
# requires PIC, and its C++ library throws into the extension, so it uses the
# extension's WebAssembly exceptions. VCPKG_C_FLAGS does not reach Emscripten port
# builds.
if(PORT STREQUAL "hdf5")
  set(VCPKG_CMAKE_CONFIGURE_OPTIONS "-DCMAKE_C_FLAGS=-DFE_INVALID=0 -fPIC"
                                    "-DCMAKE_CXX_FLAGS=-DFE_INVALID=0 -fPIC -fwasm-exceptions")
endif()
