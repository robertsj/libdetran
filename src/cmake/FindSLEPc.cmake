# - Find SLEPc.
#
# This module prefers SLEPc's pkg-config metadata and falls back to the
# traditional SLEPC_DIR / PETSC_ARCH layout.
#
# Result variables:
#
#   SLEPC_FOUND
#   SLEPC_VERSION
#   SLEPC_INCLUDES
#   SLEPC_LIBRARIES
#
# Imported target:
#
#   SLEPc::SLEPc

include(FindPackageHandleStandardArgs)

find_package(PkgConfig QUIET)

set(_SLEPC_PC_FOUND FALSE)
if(PKG_CONFIG_FOUND)
  pkg_check_modules(_SLEPC QUIET SLEPc)
  if(NOT _SLEPC_FOUND)
    pkg_check_modules(_SLEPC QUIET slepc)
  endif()
  if(_SLEPC_FOUND)
    set(_SLEPC_PC_FOUND TRUE)
  endif()
endif()

if(_SLEPC_PC_FOUND)
  set(SLEPC_VERSION   "${_SLEPC_VERSION}")
  set(SLEPC_INCLUDES  "${_SLEPC_INCLUDE_DIRS}")
  set(SLEPC_LIBRARIES "${_SLEPC_LINK_LIBRARIES}")
  if(NOT SLEPC_LIBRARIES)
    set(SLEPC_LIBRARIES "${_SLEPC_LIBRARIES}")
  endif()
else()
  find_path(SLEPC_DIR include/slepc.h
            HINTS ENV SLEPC_DIR
            DOC "SLEPc installation prefix")

  if(SLEPC_DIR)
    set(_SLEPC_PREFIX_INCLUDE "${SLEPC_DIR}/include")
    set(_SLEPC_ARCH_INCLUDE "")
    set(_SLEPC_LIBRARY_HINTS "${SLEPC_DIR}/lib")
    if(PETSC_ARCH)
      set(_SLEPC_ARCH_INCLUDE "${SLEPC_DIR}/${PETSC_ARCH}/include")
      list(APPEND _SLEPC_LIBRARY_HINTS "${SLEPC_DIR}/${PETSC_ARCH}/lib")
    elseif(DEFINED ENV{PETSC_ARCH})
      set(_SLEPC_ARCH_INCLUDE "${SLEPC_DIR}/$ENV{PETSC_ARCH}/include")
      list(APPEND _SLEPC_LIBRARY_HINTS "${SLEPC_DIR}/$ENV{PETSC_ARCH}/lib")
    endif()
  endif()

  find_path(SLEPC_INCLUDE_DIR slepc.h
            HINTS ${_SLEPC_PREFIX_INCLUDE}
                  ${_SLEPC_ARCH_INCLUDE}
            NO_DEFAULT_PATH)
  find_library(SLEPC_LIBRARY slepc
               HINTS ${_SLEPC_LIBRARY_HINTS}
               NO_DEFAULT_PATH)

  set(SLEPC_INCLUDES ${SLEPC_INCLUDE_DIR})
  if(_SLEPC_ARCH_INCLUDE AND EXISTS "${_SLEPC_ARCH_INCLUDE}/slepcconf.h")
    list(APPEND SLEPC_INCLUDES "${_SLEPC_ARCH_INCLUDE}")
  endif()
  set(SLEPC_LIBRARIES ${SLEPC_LIBRARY})

  if(EXISTS "${SLEPC_INCLUDE_DIR}/slepcversion.h")
    file(STRINGS "${SLEPC_INCLUDE_DIR}/slepcversion.h" _SLEPC_VERSION_LINES
         REGEX "#define SLEPC_VERSION_(MAJOR|MINOR|SUBMINOR) ")
    foreach(_line ${_SLEPC_VERSION_LINES})
      string(REGEX REPLACE " +" ";" _fields "${_line}")
      list(GET _fields 1 _var)
      list(GET _fields 2 _val)
      set(${_var} "${_val}")
    endforeach()
    if(DEFINED SLEPC_VERSION_MAJOR)
      set(SLEPC_VERSION
          "${SLEPC_VERSION_MAJOR}.${SLEPC_VERSION_MINOR}.${SLEPC_VERSION_SUBMINOR}")
    endif()
  endif()
endif()

find_package_handle_standard_args(SLEPc
  REQUIRED_VARS SLEPC_INCLUDES SLEPC_LIBRARIES
  VERSION_VAR SLEPC_VERSION)

if(SLEPC_FOUND AND NOT TARGET SLEPc::SLEPc)
  add_library(SLEPc::SLEPc INTERFACE IMPORTED)
  set_target_properties(SLEPc::SLEPc PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${SLEPC_INCLUDES}"
    INTERFACE_LINK_LIBRARIES "${SLEPC_LIBRARIES}")
endif()

mark_as_advanced(SLEPC_DIR SLEPC_INCLUDES SLEPC_LIBRARIES)
