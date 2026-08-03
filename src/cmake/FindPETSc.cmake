# - Find PETSc.
#
# This module prefers PETSc's pkg-config metadata, which is installed by
# current PETSc releases.  It falls back to the traditional PETSC_DIR /
# PETSC_ARCH layout for older local builds.
#
# Result variables:
#
#   PETSC_FOUND
#   PETSC_VERSION
#   PETSC_INCLUDES
#   PETSC_LIBRARIES
#   PETSC_DEFINITIONS
#
# Imported target:
#
#   PETSc::PETSc

include(FindPackageHandleStandardArgs)

find_package(PkgConfig QUIET)

set(_PETSC_PC_FOUND FALSE)
if(PKG_CONFIG_FOUND)
  pkg_check_modules(_PETSC QUIET PETSc)
  if(NOT _PETSC_FOUND)
    pkg_check_modules(_PETSC QUIET petsc)
  endif()
  if(_PETSC_FOUND)
    set(_PETSC_PC_FOUND TRUE)
  endif()
endif()

if(_PETSC_PC_FOUND)
  set(PETSC_VERSION     "${_PETSC_VERSION}")
  set(PETSC_INCLUDES    "${_PETSC_INCLUDE_DIRS}")
  set(PETSC_LIBRARIES   "${_PETSC_LINK_LIBRARIES}")
  if(NOT PETSC_LIBRARIES)
    set(PETSC_LIBRARIES "${_PETSC_LIBRARIES}")
  endif()
  set(PETSC_DEFINITIONS "${_PETSC_CFLAGS_OTHER}")
else()
  find_path(PETSC_DIR include/petsc.h
            HINTS ENV PETSC_DIR
            DOC "PETSc installation prefix")

  if(PETSC_DIR AND NOT PETSC_ARCH)
    if(DEFINED ENV{PETSC_ARCH})
      set(PETSC_ARCH "$ENV{PETSC_ARCH}" CACHE STRING "PETSc build architecture")
    elseif(EXISTS "${PETSC_DIR}/lib/petsc/conf/petscvariables")
      set(PETSC_ARCH "" CACHE STRING "PETSc build architecture")
    else()
      file(GLOB _PETSC_ARCH_CANDIDATES
           LIST_DIRECTORIES TRUE
           "${PETSC_DIR}/*/include/petscconf.h")
      if(_PETSC_ARCH_CANDIDATES)
        list(GET _PETSC_ARCH_CANDIDATES 0 _PETSC_ARCH_CONF)
        get_filename_component(_PETSC_ARCH_INCLUDE "${_PETSC_ARCH_CONF}" DIRECTORY)
        get_filename_component(_PETSC_ARCH_DIR "${_PETSC_ARCH_INCLUDE}" DIRECTORY)
        get_filename_component(_PETSC_ARCH "${_PETSC_ARCH_DIR}" NAME)
        set(PETSC_ARCH "${_PETSC_ARCH}" CACHE STRING "PETSc build architecture")
      endif()
    endif()
  endif()

  set(_PETSC_PREFIX_INCLUDE "${PETSC_DIR}/include")
  set(_PETSC_ARCH_INCLUDE "")
  set(_PETSC_LIBRARY_HINTS "${PETSC_DIR}/lib")
  if(PETSC_ARCH)
    set(_PETSC_ARCH_INCLUDE "${PETSC_DIR}/${PETSC_ARCH}/include")
    list(APPEND _PETSC_LIBRARY_HINTS "${PETSC_DIR}/${PETSC_ARCH}/lib")
  endif()

  find_path(PETSC_INCLUDE_DIR petsc.h
            HINTS ${_PETSC_PREFIX_INCLUDE}
                  ${_PETSC_ARCH_INCLUDE}
            NO_DEFAULT_PATH)
  find_library(PETSC_LIBRARY petsc
               HINTS ${_PETSC_LIBRARY_HINTS}
               NO_DEFAULT_PATH)

  set(PETSC_INCLUDES ${PETSC_INCLUDE_DIR})
  if(_PETSC_ARCH_INCLUDE AND EXISTS "${_PETSC_ARCH_INCLUDE}/petscconf.h")
    list(APPEND PETSC_INCLUDES "${_PETSC_ARCH_INCLUDE}")
  endif()
  set(PETSC_LIBRARIES ${PETSC_LIBRARY})
  set(PETSC_DEFINITIONS "")

  if(EXISTS "${PETSC_INCLUDE_DIR}/petscversion.h")
    file(STRINGS "${PETSC_INCLUDE_DIR}/petscversion.h" _PETSC_VERSION_LINES
         REGEX "#define PETSC_VERSION_(MAJOR|MINOR|SUBMINOR) ")
    foreach(_line ${_PETSC_VERSION_LINES})
      string(REGEX REPLACE " +" ";" _fields "${_line}")
      list(GET _fields 1 _var)
      list(GET _fields 2 _val)
      set(${_var} "${_val}")
    endforeach()
    if(DEFINED PETSC_VERSION_MAJOR)
      set(PETSC_VERSION
          "${PETSC_VERSION_MAJOR}.${PETSC_VERSION_MINOR}.${PETSC_VERSION_SUBMINOR}")
    endif()
  endif()
endif()

find_package_handle_standard_args(PETSc
  REQUIRED_VARS PETSC_INCLUDES PETSC_LIBRARIES
  VERSION_VAR PETSC_VERSION)

if(PETSC_FOUND AND NOT TARGET PETSc::PETSc)
  add_library(PETSc::PETSc INTERFACE IMPORTED)
  set_target_properties(PETSc::PETSc PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES "${PETSC_INCLUDES}"
    INTERFACE_LINK_LIBRARIES "${PETSC_LIBRARIES}")
  if(PETSC_DEFINITIONS)
    set_target_properties(PETSc::PETSc PROPERTIES
      INTERFACE_COMPILE_OPTIONS "${PETSC_DEFINITIONS}")
  endif()
endif()

mark_as_advanced(PETSC_DIR PETSC_ARCH PETSC_INCLUDES PETSC_LIBRARIES PETSC_DEFINITIONS)
