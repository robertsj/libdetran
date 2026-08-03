#include <gtest/gtest.h>

#include "geometry/QuadraticFeature.hh"
#include "geometry/QuadraticSurfaceFactory.hh"
#include <memory>

using namespace detran_geometry;

namespace
{

const QuadraticSurface&
as_quadratic(const Surface::SP_surface &surface)
{
  const auto quadratic = std::dynamic_pointer_cast<QuadraticSurface>(surface);
  EXPECT_TRUE(static_cast<bool>(quadratic));
  return *quadratic;
}

}

TEST(QuadraticFeature, SurfaceExposesCoefficientsAndHomogeneousMatrix)
{
  QuadraticSurface surface(1.0, 2.0, 3.0, 4.0, 5.0,
                           6.0, 7.0, 8.0, 9.0, 10.0);

  const auto c = surface.coefficients();
  EXPECT_DOUBLE_EQ(c[0], 1.0);
  EXPECT_DOUBLE_EQ(c[3], 4.0);
  EXPECT_DOUBLE_EQ(c[9], 10.0);

  const auto q = surface.homogeneous_matrix();
  EXPECT_DOUBLE_EQ(q[0], 1.0);
  EXPECT_DOUBLE_EQ(q[1], 2.0);
  EXPECT_DOUBLE_EQ(q[2], 2.5);
  EXPECT_DOUBLE_EQ(q[3], 3.5);
  EXPECT_DOUBLE_EQ(q[15], 10.0);
}

TEST(QuadraticFeature, CenteredSphereMidplaneSliceIsCircle)
{
  const auto sphere = QuadraticSurfaceFactory::CreateSphere(0.5, 0.5, 0.5, 0.49);
  const Conic2D circle =
      slice_quadratic_surface(as_quadratic(sphere), "xy", 0.5, 7, "sphere_slice");

  EXPECT_EQ(circle.plane(), "xy");
  EXPECT_EQ(circle.axis_labels()[0], "x");
  EXPECT_EQ(circle.axis_labels()[1], "y");
  EXPECT_TRUE(circle.is_ellipse());
  EXPECT_EQ(circle.material(), 7);
  EXPECT_EQ(circle.source(), "sphere_slice");
  EXPECT_NEAR(circle.center()[0], 0.5, 1.0e-12);
  EXPECT_NEAR(circle.center()[1], 0.5, 1.0e-12);
  EXPECT_NEAR(circle.axes()[0], 0.49, 1.0e-12);
  EXPECT_NEAR(circle.axes()[1], 0.49, 1.0e-12);
  EXPECT_LT(circle.evaluate(0.5, 0.5), 0.0);
  EXPECT_NEAR(circle.evaluate(0.99, 0.5), 0.0, 1.0e-12);
  EXPECT_FALSE(circle.contains(1.0, 0.5));

  const auto bounds = circle.bounds();
  EXPECT_NEAR(bounds[0], 0.01, 1.0e-12);
  EXPECT_NEAR(bounds[1], 0.99, 1.0e-12);
  EXPECT_NEAR(bounds[2], 0.01, 1.0e-12);
  EXPECT_NEAR(bounds[3], 0.99, 1.0e-12);
}

TEST(QuadraticFeature, SpheroidSlicesReportEllipseTangentAndMiss)
{
  const auto spheroid =
      QuadraticSurfaceFactory::CreateSpheroid(0.5, 0.5, 0.5,
                                             0.49, 0.245, 0.1225);

  const Conic2D midplane =
      slice_quadratic_surface(as_quadratic(spheroid), "xy", 0.5);
  EXPECT_TRUE(midplane.has_real_points());
  EXPECT_TRUE(midplane.is_ellipse());
  EXPECT_NEAR(midplane.axes()[0], 0.49, 1.0e-12);
  EXPECT_NEAR(midplane.axes()[1], 0.245, 1.0e-12);

  const Conic2D tangent =
      slice_quadratic_surface(as_quadratic(spheroid), "xy", 0.6225);
  EXPECT_TRUE(tangent.has_real_points());
  EXPECT_TRUE(tangent.is_point());
  EXPECT_NEAR(tangent.center()[0], 0.5, 1.0e-12);
  EXPECT_NEAR(tangent.center()[1], 0.5, 1.0e-12);
  EXPECT_EQ(tangent.sample_points().size(), 1u);

  const Conic2D miss =
      slice_quadratic_surface(as_quadratic(spheroid), "xy", 0.7);
  EXPECT_FALSE(miss.has_real_points());
}

TEST(QuadraticFeature, SpheroidProjectionGivesExactCoordinateFootprints)
{
  const auto spheroid =
      QuadraticSurfaceFactory::CreateSpheroid(0.35, 0.65, 0.45,
                                             0.34, 0.17, 0.085);

  const Conic2D xy =
      project_quadratic_surface(as_quadratic(spheroid), "xy", 7);
  EXPECT_TRUE(xy.is_ellipse());
  EXPECT_NEAR(xy.center()[0], 0.35, 1.0e-12);
  EXPECT_NEAR(xy.center()[1], 0.65, 1.0e-12);
  EXPECT_NEAR(xy.axes()[0], 0.34, 1.0e-12);
  EXPECT_NEAR(xy.axes()[1], 0.17, 1.0e-12);
  EXPECT_TRUE(xy.contains(0.35, 0.65));
  EXPECT_FALSE(xy.contains(0.70, 0.65));

  const Conic2D xz =
      project_quadratic_surface(as_quadratic(spheroid), "xz", 7);
  EXPECT_NEAR(xz.center()[0], 0.35, 1.0e-12);
  EXPECT_NEAR(xz.center()[1], 0.45, 1.0e-12);
  EXPECT_NEAR(xz.axes()[0], 0.34, 1.0e-12);
  EXPECT_NEAR(xz.axes()[1], 0.085, 1.0e-12);

  const Conic2D yz =
      project_quadratic_surface(as_quadratic(spheroid), "yz", 7);
  EXPECT_NEAR(yz.center()[0], 0.65, 1.0e-12);
  EXPECT_NEAR(yz.center()[1], 0.45, 1.0e-12);
  EXPECT_NEAR(yz.axes()[0], 0.17, 1.0e-12);
  EXPECT_NEAR(yz.axes()[1], 0.085, 1.0e-12);
}

TEST(QuadraticFeature, SliceSubstitutionPreservesGeneralCrossTerms)
{
  // (x + y - 1)^2 + z^2 - 0.25 = 0, sliced at z = 0.
  QuadraticSurface surface(1.0, 1.0, 1.0, 2.0, 0.0,
                           0.0, -2.0, -2.0, 0.0, 0.75);
  const Conic2D conic = slice_quadratic_surface(surface, "xy", 0.0);
  const auto c = conic.coefficients();

  EXPECT_NEAR(c[0], 1.0, 1.0e-12);
  EXPECT_NEAR(c[1], 2.0, 1.0e-12);
  EXPECT_NEAR(c[2], 1.0, 1.0e-12);
  EXPECT_NEAR(c[3], -2.0, 1.0e-12);
  EXPECT_NEAR(c[4], -2.0, 1.0e-12);
  EXPECT_NEAR(c[5], 0.75, 1.0e-12);
}
