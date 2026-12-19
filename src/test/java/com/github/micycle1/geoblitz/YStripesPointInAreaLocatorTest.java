package com.github.micycle1.geoblitz;

import static org.junit.jupiter.api.Assertions.assertEquals;

import java.util.ArrayList;
import java.util.List;
import java.util.SplittableRandom;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.algorithm.locate.IndexedPointInAreaLocator;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.Location;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.io.WKTReader;

class YStripesPointInAreaLocatorTest {

	private static final GeometryFactory GF = new GeometryFactory();

	@Test
	void randomStarPolygons() {
		SplittableRandom r = new SplittableRandom(1);
		for (int t = 0; t < 50; t++) {
			assertMatchesJts(star(r, 3 + r.nextInt(400), r.nextBoolean()), r);
		}
	}

	@Test
	void manyHoles() {
		SplittableRandom r = new SplittableRandom(2);
		assertMatchesJts(holes(4, 4), r); // below hole-index threshold
		assertMatchesJts(holes(20, 8), r);
		assertMatchesJts(holes(30, 4), r); // diamonds
		assertMatchesJts(holes(25, 5), r);
	}

	@Test
	void zigzag() {
		SplittableRandom r = new SplittableRandom(3);
		assertMatchesJts(zigzag(10), r);
		assertMatchesJts(zigzag(2_000), r);
	}

	@Test
	void axisAlignedAndDegenerate() throws Exception {
		SplittableRandom r = new SplittableRandom(4);
		WKTReader w = new WKTReader();
		String[] wkts = { "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))", //
				"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (2 2, 4 2, 4 4, 2 4, 2 2), (6 6, 8 6, 8 8, 6 8, 6 6))", //
				"POLYGON ((0 0, 5 0, 10 0, 10 0, 10 5, 10 10, 5 10, 0 10, 0 5, 0 0))", // collinear + repeated vertices
				"POLYGON ((0 0, 4 0, 4 2, 6 2, 6 0, 10 0, 10 4, 8 4, 8 6, 10 6, 10 10, 0 10, 0 0))", // notches
				"POLYGON ((0 0, 10 0, 10 1, 0 1, 0 0))", // thin
				"POLYGON ((0 0, 1 0, 1 1000, 0 1000, 0 0))", // tall
				"MULTIPOLYGON (((0 0, 2 0, 2 2, 0 2, 0 0)), ((2 0, 4 0, 4 2, 2 2, 2 0)), ((10 10, 12 10, 11 12, 10 10)))", //
				"GEOMETRYCOLLECTION (POLYGON ((0 0, 2 0, 2 2, 0 2, 0 0)), LINESTRING (5 5, 6 6), POINT (1 1))", //
				"POLYGON EMPTY", "MULTIPOLYGON EMPTY", "POINT (1 1)" };
		for (String wkt : wkts) {
			assertMatchesJts(w.read(wkt), r);
		}
	}

	@Test
	void manyComponents() {
		// edge-sharing grid squares plus separated stars with holes: deep enough for a
		// multi-layer tree, with points exactly on shared edges and corners
		SplittableRandom r = new SplittableRandom(5);
		List<Polygon> ps = new ArrayList<>();
		for (int i = 0; i < 30; i++) {
			for (int j = 0; j < 30; j++) {
				ps.add(GF.createPolygon(new Coordinate[] { new Coordinate(i, j), new Coordinate(i + 1, j), new Coordinate(i + 1, j + 1),
						new Coordinate(i, j + 1), new Coordinate(i, j) }));
			}
		}
		for (int k = 0; k < 300; k++) {
			Polygon s = star(r, 3 + r.nextInt(30), true);
			double dx = 150 + 250 * (k % 20), dy = 150 + 250 * (k / 20);
			ps.add((Polygon) s.buffer(0).getGeometryN(0).copy());
			ps.get(ps.size() - 1).apply((org.locationtech.jts.geom.CoordinateFilter) c -> {
				c.x += dx;
				c.y += dy;
			});
			ps.get(ps.size() - 1).geometryChanged();
		}
		assertMatchesJts(GF.createMultiPolygon(ps.toArray(new Polygon[0])), r);
		assertMatchesJts(GF.createMultiPolygon(ps.subList(0, 20).toArray(new Polygon[0])), r); // flat (unlayered) tree
	}

	@Test
	void emptyPolygonIsExterior() {
		var loc = new YStripesPointInAreaLocator(GF.createPolygon());
		assertEquals(Location.EXTERIOR, loc.locate(new Coordinate(0, 0)));
		assertEquals(Location.EXTERIOR, loc.locate(0, 0));
	}

	/**
	 * Compares against JTS at random points, every vertex, edge midpoints (often
	 * exactly on the boundary for axis-aligned edges) and points at every vertex's
	 * Y-coordinate (exercising stripe boundaries and horizontal-ray degeneracies).
	 */
	private static void assertMatchesJts(Geometry g, SplittableRandom r) {
		var expected = new IndexedPointInAreaLocator(g);
		var actual = new YStripesPointInAreaLocator(g);
		List<Coordinate> pts = new ArrayList<>();
		Envelope e = g.isEmpty() ? new Envelope(0, 1, 0, 1) : g.getEnvelopeInternal();
		double w = Math.max(1, e.getWidth()), h = Math.max(1, e.getHeight());
		for (int i = 0; i < 5_000; i++) {
			pts.add(new Coordinate(r.nextDouble(e.getMinX() - 0.1 * w, e.getMaxX() + 0.1 * w + 1e-9),
					r.nextDouble(e.getMinY() - 0.1 * h, e.getMaxY() + 0.1 * h + 1e-9)));
		}
		Coordinate[] cs = g.getCoordinates();
		for (int i = 0; i < cs.length; i++) {
			Coordinate c = cs[i];
			pts.add(c);
			if (i + 1 < cs.length) {
				pts.add(new Coordinate((c.x + cs[i + 1].x) / 2, (c.y + cs[i + 1].y) / 2));
			}
			pts.add(new Coordinate(r.nextDouble(e.getMinX() - 1, e.getMaxX() + 1), c.y));
			pts.add(new Coordinate(c.x, r.nextDouble(e.getMinY() - 1, e.getMaxY() + 1)));
		}
		for (Coordinate p : pts) {
			assertEquals(expected.locate(p), actual.locate(p), () -> "Mismatch at " + p + " for " + g.getGeometryType() + " with " + g.getNumPoints() + " pts");
			assertEquals(actual.locate(p), actual.locate(p.x, p.y));
		}
	}

	private static Polygon star(SplittableRandom r, int n, boolean quantize) {
		Coordinate[] c = new Coordinate[n + 1];
		for (int i = 0; i < n; i++) {
			double a = 2 * Math.PI * i / n;
			double rad = r.nextDouble(10, 100);
			double x = rad * Math.cos(a), y = rad * Math.sin(a);
			c[i] = quantize ? new Coordinate(Math.rint(x), Math.rint(y)) : new Coordinate(x, y);
		}
		c[n] = c[0].copy();
		return GF.createPolygon(c);
	}

	private static Polygon holes(int k, int segs) {
		double size = 1000, cell = size / k, rad = cell * 0.3;
		LinearRing shell = GF.createLinearRing(new Coordinate[] { new Coordinate(0, 0), new Coordinate(size, 0), new Coordinate(size, size),
				new Coordinate(0, size), new Coordinate(0, 0) });
		List<LinearRing> hs = new ArrayList<>();
		for (int i = 0; i < k; i++) {
			for (int j = 0; j < k; j++) {
				double cx = (i + 0.5) * cell, cy = (j + 0.5) * cell;
				Coordinate[] c = new Coordinate[segs + 1];
				for (int s = 0; s < segs; s++) {
					double a = 2 * Math.PI * s / segs;
					c[s] = new Coordinate(Math.rint(cx + rad * Math.cos(a)), Math.rint(cy + rad * Math.sin(a)));
				}
				c[segs] = c[0];
				hs.add(GF.createLinearRing(c));
			}
		}
		return GF.createPolygon(shell, hs.toArray(new LinearRing[0]));
	}

	private static Polygon zigzag(int teeth) {
		List<Coordinate> c = new ArrayList<>();
		c.add(new Coordinate(0, 0));
		c.add(new Coordinate(teeth * 2, 0));
		for (int t = teeth; t > 0; t--) {
			c.add(new Coordinate(2 * t, 100));
			c.add(new Coordinate(2 * t - 1, 10));
		}
		c.add(new Coordinate(0, 100));
		c.add(new Coordinate(0, 0));
		return GF.createPolygon(c.toArray(new Coordinate[0]));
	}
}
