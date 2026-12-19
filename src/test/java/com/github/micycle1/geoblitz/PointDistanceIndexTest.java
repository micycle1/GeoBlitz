package com.github.micycle1.geoblitz;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.Random;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.Point;
import org.locationtech.jts.io.WKTReader;
import org.locationtech.jts.operation.distance.IndexedFacetDistance;

class PointDistanceIndexTest {

	private static final double TOLERANCE = 1e-9;
	private final GeometryFactory gf = new GeometryFactory();

	@Test
	void testAgainstJTSIndexedFacetDistance() {
		long seed = 12345L;
		// Create a random complex polygon
		Geometry polygon = GeomMaker.make(100, seed);

		PointDistanceIndex ild = new PointDistanceIndex(polygon);
		IndexedFacetDistance ifd = new IndexedFacetDistance(polygon);

		// Random query points
		var rnd = new Random(seed);
		for (int i = 0; i < 1000; i++) {
			double x = rnd.nextDouble() * 1200 - 100; // range slightly larger than typical 0-1000 GeomMaker
			double y = rnd.nextDouble() * 1200 - 100;
			Coordinate c = new Coordinate(x, y);
			Point p = gf.createPoint(c);

			double distJTS = ifd.distance(p);
			double distILD = ild.unsignedDistance(c);

			assertEquals(distJTS, distILD, TOLERANCE, "Distance mismatch at " + c);
		}
	}

	@Test
	void testSignedDistance() {
		Geometry poly = GeomMaker.make(50, 1337); // Generates a polygon
		PointDistanceIndex ild = new PointDistanceIndex(poly);

		// Internal point
		Point centroid = poly.getCentroid();
		// Ensure centroid is actually inside (it might not be for concave polys, but
		// GeomMaker usually makes star-ish shapes or we can checking contains)
		if (poly.contains(centroid)) {
			double d = ild.distance(centroid.getCoordinate());
			assertTrue(d >= 0, "Interior point should have positive distance");
		}

		// External point (far away)
		Coordinate outside = new Coordinate(-10000, -10000);
		double dOut = ild.distance(outside);
		assertTrue(dOut < 0, "Exterior point should have negative distance");

		// Boundary point
		Coordinate boundaryPt = poly.getCoordinates()[0];
		double dBound = ild.distance(boundaryPt);
		assertEquals(0, dBound, TOLERANCE, "Boundary point should be 0 distance");
	}

	@Test
	void testMixedObstaclesAgainstJTS() throws Exception {
		WKTReader r = new WKTReader(gf);
		Geometry boundary = GeomMaker.make(200, 7L);
		// lines with repeated vertices, points, and a polygon
		Geometry obstacles = r.read("GEOMETRYCOLLECTION(" //
				+ "LINESTRING(100 100, 100 100, 200 150, 200 150, 200 150, 300 120, 310 400)," //
				+ "MULTIPOINT((500 500), (650 420))," //
				+ "POLYGON((400 400, 450 400, 450 450, 400 450, 400 400)))");
		Geometry all = gf.createGeometryCollection(new Geometry[] { boundary, obstacles });

		for (int facetCoords : new int[] { 2, 3, 8, 32 }) {
			PointDistanceIndex idx = new PointDistanceIndex(boundary, obstacles, facetCoords);
			IndexedFacetDistance ifd = new IndexedFacetDistance(all);
			var rnd = new Random(99);
			for (int i = 0; i < 2000; i++) {
				double x = rnd.nextDouble() * 1400 - 200;
				double y = rnd.nextDouble() * 1400 - 200;
				double expected = ifd.distance(gf.createPoint(new Coordinate(x, y)));
				assertEquals(expected, idx.unsignedDistance(x, y), TOLERANCE);
				assertEquals(expected, idx.unsignedDistance(new Coordinate(x, y)), TOLERANCE);
				assertEquals(expected, Math.abs(idx.distance(x, y)), TOLERANCE);
			}
		}
	}

	@Test
	void testSingletonAndTinyIndexes() throws Exception {
		WKTReader r = new WKTReader(gf);
		// single facet (one segment)
		PointDistanceIndex seg = new PointDistanceIndex(null, r.read("LINESTRING(0 0, 10 0)"));
		assertEquals(5, seg.unsignedDistance(5, 5), TOLERANCE);
		assertEquals(5, seg.unsignedDistance(-3, 4), TOLERANCE);
		// single point
		PointDistanceIndex pt = new PointDistanceIndex(null, r.read("POINT(3 4)"));
		assertEquals(5, pt.unsignedDistance(0, 0), TOLERANCE);
		// fully degenerate line => empty index
		PointDistanceIndex empty = new PointDistanceIndex(null, r.read("LINESTRING(1 1, 1 1)"));
		assertTrue(Double.isNaN(empty.unsignedDistance(0, 0)));
		// LinearRing boundary is signed
		PointDistanceIndex ring = new PointDistanceIndex(r.read("LINEARRING(0 0, 10 0, 10 10, 0 10, 0 0)"));
		assertEquals(5, ring.distance(5, 5), TOLERANCE);
		assertEquals(-5, ring.distance(-5, 5), TOLERANCE);
	}

	@Test
	void testSignWithPolygonalObstacle() throws Exception {
		WKTReader r = new WKTReader(gf);
		PointDistanceIndex idx = new PointDistanceIndex(r.read("POLYGON((0 0, 100 0, 100 100, 0 100, 0 0))"),
				r.read("POLYGON((40 40, 60 40, 60 60, 40 60, 40 40))"));
		assertEquals(-5, idx.distance(50, 55), TOLERANCE); // inside hole obstacle => exterior
		assertEquals(10, idx.distance(30, 50), TOLERANCE);
	}

	@Test
	void testInvalidInputs() throws Exception {
		WKTReader r = new WKTReader(gf);
		assertThrows(IllegalArgumentException.class, () -> new PointDistanceIndex(null, null));
		assertThrows(IllegalArgumentException.class, () -> new PointDistanceIndex(r.read("LINESTRING(0 0, 1 1)")));
		assertThrows(IllegalArgumentException.class, () -> new PointDistanceIndex(null, r.read("POINT(0 0)"), 1));
	}
}
