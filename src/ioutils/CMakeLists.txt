#------------------------------------------------------------------------------#
# src/ioutils/CMakeLists.txt
#------------------------------------------------------------------------------#

set(LIB_NAME "ioutils")

#------------------------------------------------------------------------------#
# SOURCE
#------------------------------------------------------------------------------#

set(SRC
    IO_HDF5.cc
    SiloOutput.cc
    PPMPlotter.cc
    PPMOutput.cc
    ColorMap.cc
)

#------------------------------------------------------------------------------#
# LINKED LIBRARIES
#------------------------------------------------------------------------------#

set(LINKED_LIBS
    material
    geometry
    utilities
    transport
    ${HDF5_LIBRARIES}       
    ${Silo_LIBRARIES}          
)

#------------------------------------------------------------------------------#
# LIBRARY
#------------------------------------------------------------------------------#

setup_detran_library(${LIB_NAME} "${SRC}" "${LINKED_LIBS}")

if(DETRAN_ENABLE_HDF5)
  target_include_directories(${LIB_NAME} PUBLIC ${HDF5_INCLUDE_DIR})
endif()
