package com.github.micycle1.geoblitz;

import java.util.ArrayList;
import java.util.List;

import org.locationtech.jts.algorithm.locate.PointOnGeometryLocator;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryCollection;
import org.locationtech.jts.geom.Location;
import org.locationtech.jts.geom.Polygon;

/**
 * Point-in-area locator for areal Geometries that uses per-polygon Y-stripe
 * locators to test points efficiently.
 * <p>
 * Each polygonal component of the input Geometry is handled by a
 * YStripesPointInPolygonLocator; when multiple polygonal components are present
 * these per-polygon locators are organized in an R-tree, which is traversed
 * without allocation and stops as soon as the point is found to be interior to
 * a component.
 * <p>
 * Instances are immutable and safe for concurrent use, and are intended for
 * repeated point-in-area queries against a fixed Geometry.
 *
 * @author Michael Carleton
 * @see YStripesPointInPolygonLocator
 */
public final class YStripesPointInAreaLocator implements PointOnGeometryLocator {

	/**
	 * Location codes are ordered INTERIOR (0) &lt; BOUNDARY (1) &lt; EXTERIOR (2),
	 * so combining component results is a minimum, terminating at INTERIOR. The
	 * tree has already tested each polygon's envelope (which is its shell
	 * envelope), so the envelope check is skipped.
	 */
	private static final HPRtreeX.PointEvaluator<YStripesPointInPolygonLocator> CLASSIFIER = YStripesPointInPolygonLocator::locateInEnvelope;

	private final YStripesPointInPolygonLocator single;
	private final HPRtreeX<YStripesPointInPolygonLocator> tree;

	/**
	 * Creates a new locator for the given geometry.
	 *
	 * @param geom the geometry to index
	 */
	public YStripesPointInAreaLocator(Geometry geom) {
		if (geom == null) {
			throw new IllegalArgumentException("Geometry is null");
		}

		if (geom instanceof Polygon && !geom.isEmpty()) {
			single = new YStripesPointInPolygonLocator((Polygon) geom);
			tree = null;
			return;
		}

		final List<Polygon> polys = new ArrayList<>();
		collectPolygons(geom, polys);

		if (polys.isEmpty()) {
			single = null;
			tree = null;
			return;
		}

		if (polys.size() == 1) {
			single = new YStripesPointInPolygonLocator(polys.get(0));
			tree = null;
			return;
		}

		final HPRtreeX<YStripesPointInPolygonLocator> t = new HPRtreeX<>();
		for (Polygon p : polys) {
			t.insert(p.getEnvelopeInternal(), new YStripesPointInPolygonLocator(p));
		}
		t.build();

		single = null;
		tree = t;
	}

	/**
	 * Determines the {@link Location} of a point in an areal {@link Geometry}.
	 *
	 * @param p the point to test
	 * @return the location of the point in the geometry
	 */
	@Override
	public int locate(Coordinate p) {
		return locate(p.x, p.y);
	}

	/**
	 * Determines the {@link Location} of a point in an areal {@link Geometry}.
	 *
	 * @param x the x-coordinate of the point to test
	 * @param y the y-coordinate of the point to test
	 * @return the location of the point in the geometry
	 */
	public int locate(double x, double y) {
		if (single != null) {
			return single.locate(x, y);
		}
		if (tree == null) {
			return Location.EXTERIOR;
		}
		return tree.queryPointMin(x, y, CLASSIFIER, Location.EXTERIOR, Location.INTERIOR);
	}

	private static void collectPolygons(Geometry g, List<Polygon> out) {
		if (g instanceof Polygon) {
			if (!g.isEmpty()) {
				out.add((Polygon) g);
			}
			return;
		}
		if (g instanceof GeometryCollection) {
			GeometryCollection gc = (GeometryCollection) g;
			for (int i = 0; i < gc.getNumGeometries(); i++) {
				collectPolygons(gc.getGeometryN(i), out);
			}
		}
	}
}
