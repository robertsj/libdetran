#------------------------------------------------------------------------------#
# src/boundary/test/CMakeLists.txt
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
# Create test executables
#------------------------------------------------------------------------------#

ADD_EXECUTABLE(test_BoundarySN                  test_BoundarySN.cc)
TARGET_LINK_LIBRARIES(test_BoundarySN           boundary)

ADD_EXECUTABLE(test_BoundaryMOC                 test_BoundaryMOC.cc)
TARGET_LINK_LIBRARIES(test_BoundaryMOC          boundary)

ADD_EXECUTABLE(test_BoundaryDiffusion           test_BoundaryDiffusion.cc)
TARGET_LINK_LIBRARIES(test_BoundaryDiffusion    boundary)

#------------------------------------------------------------------------------#
# Define tests
#------------------------------------------------------------------------------#

ADD_TEST(test_BoundarySN            test_BoundarySN         0)
ADD_TEST(test_BoundaryMOC_reflect       test_BoundaryMOC    0)
ADD_TEST(test_BoundaryMOC_interpolate   test_BoundaryMOC    1)
ADD_TEST(test_BoundaryMOC_periodic      test_BoundaryMOC    2)
ADD_TEST(test_BoundaryMOC_rotational    test_BoundaryMOC    3)
ADD_TEST(test_BoundaryMOC_angle_update_filter
                                             test_BoundaryMOC    4)
ADD_TEST(test_BoundaryMOC_psi_reflect_round_trip
                                             test_BoundaryMOC    5)
ADD_TEST(test_BoundaryMOC_psi_periodic_round_trip
                                             test_BoundaryMOC    6)
ADD_TEST(test_BoundaryMOC_psi_rotational_round_trip
                                             test_BoundaryMOC    7)
ADD_TEST(test_BoundaryMOC_psi_noncyclic_selection
                                             test_BoundaryMOC    8)
ADD_TEST(test_BoundaryMOC_fixed
                                             test_BoundaryMOC    9)
ADD_TEST(test_BoundaryMOC_3d_reflect_exact
                                             test_BoundaryMOC    10)
ADD_TEST(test_BoundaryMOC_3d_barycentric
                                             test_BoundaryMOC    11)
ADD_TEST(test_BoundaryMOC_generated_reflective_tracks_have_feeds
                                             test_BoundaryMOC    12)
ADD_TEST(test_BoundaryDiffusion     test_BoundaryDiffusion  0)

SET(BOUNDARY_MOC_TESTS
    test_BoundaryMOC_reflect
    test_BoundaryMOC_interpolate
    test_BoundaryMOC_periodic
    test_BoundaryMOC_rotational
    test_BoundaryMOC_angle_update_filter
    test_BoundaryMOC_3d_reflect_exact
    test_BoundaryMOC_3d_barycentric
    test_BoundaryMOC_generated_reflective_tracks_have_feeds)

SET(BOUNDARY_MOC_REGRESSION_TESTS
    test_BoundaryMOC_psi_reflect_round_trip
    test_BoundaryMOC_psi_periodic_round_trip
    test_BoundaryMOC_psi_rotational_round_trip
    test_BoundaryMOC_psi_noncyclic_selection
    test_BoundaryMOC_fixed)

SET_TESTS_PROPERTIES(test_BoundarySN
                     PROPERTIES LABELS "boundary;sn;transport")
SET_TESTS_PROPERTIES(${BOUNDARY_MOC_TESTS}
                     PROPERTIES LABELS "boundary;moc;transport")
SET_TESTS_PROPERTIES(${BOUNDARY_MOC_REGRESSION_TESTS}
                     PROPERTIES LABELS "regression;boundary;moc;transport")
SET_TESTS_PROPERTIES(test_BoundaryDiffusion
                     PROPERTIES LABELS "boundary;diffusion")
