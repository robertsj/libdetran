#------------------------------------------------------------------------------#
# src/geometry/CMakeLists.txt
#------------------------------------------------------------------------------#

SET(LIB_NAME "geometry")

#-----------------------------------------------------------------------------#
# SOURCE
#-----------------------------------------------------------------------------#

SET(SRC
    Mesh.cc
    Mesh1D.cc
    Mesh2D.cc
    Mesh3D.cc
    PinCell.cc
    Assembly.cc
    Core.cc
    Segment.cc
    Track.cc
    TrackCollection.cc
    TrackDB.cc
    TrackSegmenter.cc
    Tracking.cc
    Tracker.cc
    QuadraticFeature.cc
    QuadraticSurface.cc
    Point.cc
    CSG.cc
    Region.cc
    RegionFactory.cc
    Geometry.cc
)

#-----------------------------------------------------------------------------#
# LINKED LIBRARIES
#-----------------------------------------------------------------------------#

set(LINKED_LIBS
    angle
    utilities
)

#-----------------------------------------------------------------------------#
# LIBRARY
#-----------------------------------------------------------------------------#

setup_detran_library(${LIB_NAME} "${SRC}" "${LINKED_LIBS}")
