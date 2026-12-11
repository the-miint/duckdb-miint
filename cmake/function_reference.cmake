# The function reference: scripts/generate-reference.py compiles the fragments
# under src/reference/ into miint_reference_data.hpp, which only
# src/function_reference.cpp includes.
#
# It runs at configure time and writes the header only when its text changes;
# docs/internals/build-system.md says why, under "Configuring needs Python 3.12
# or later" and "Write a generated header only when its text changes". Editing a
# fragment or the script reconfigures, through CMAKE_CONFIGURE_DEPENDS, and a
# fragment added or removed does too, through CONFIGURE_DEPENDS on the glob.

find_package(Python3 3.12 REQUIRED COMPONENTS Interpreter)

set(MIINT_REFERENCE_SCRIPT
    ${CMAKE_CURRENT_SOURCE_DIR}/scripts/generate-reference.py)
set(MIINT_REFERENCE_DIR ${CMAKE_CURRENT_BINARY_DIR}/reference/include)
file(GLOB_RECURSE MIINT_REFERENCE_INPUTS CONFIGURE_DEPENDS
     ${CMAKE_CURRENT_SOURCE_DIR}/src/reference/*)
set_property(
  DIRECTORY
  APPEND
  PROPERTY CMAKE_CONFIGURE_DEPENDS ${MIINT_REFERENCE_INPUTS}
           ${MIINT_REFERENCE_SCRIPT})

execute_process(
  COMMAND ${Python3_EXECUTABLE} ${MIINT_REFERENCE_SCRIPT} build --output
          ${MIINT_REFERENCE_DIR}/miint_reference_data.hpp
  RESULT_VARIABLE MIINT_REFERENCE_RESULT
  ERROR_VARIABLE MIINT_REFERENCE_ERRORS)
if(NOT MIINT_REFERENCE_RESULT EQUAL 0)
  message(
    FATAL_ERROR
      "scripts/generate-reference.py build failed (${MIINT_REFERENCE_RESULT}):\n${MIINT_REFERENCE_ERRORS}"
  )
endif()

list(APPEND MIINT_INCLUDE_DIRS ${MIINT_REFERENCE_DIR})
