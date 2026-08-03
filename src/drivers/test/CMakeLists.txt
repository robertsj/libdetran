#------------------------------------------------------------------------------#
# libdetran/src/drivers/test/CMakeLists.txt
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
# Create test executables
#------------------------------------------------------------------------------#

ADD_EXECUTABLE(test_StupidParser 
               ${CMAKE_SOURCE_DIR}/drivers/StupidParser.cc 
               test_StupidParser.cc)
target_link_libraries(test_StupidParser
                      material
                      angle
                      geometry
                      utilities
                      ioutils)

configure_file(test.h5  test.h5  COPYONLY)
configure_file(test.inp test.inp COPYONLY)

#------------------------------------------------------------------------------#
# Define tests
#------------------------------------------------------------------------------#

# StupidParser
ADD_TEST(test_StupidParser       test_StupidParser 0)
set_tests_properties(test_StupidParser
                     PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
if (DETRAN_ENABLE_HDF5)
ADD_TEST(test_StupidParser_hdf5  test_StupidParser 1)
set_tests_properties(test_StupidParser_hdf5
                     PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
endif (DETRAN_ENABLE_HDF5)
