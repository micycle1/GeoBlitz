package com.github.micycle1.geoblitz;

import java.util.Arrays;
import java.util.List;

import org.locationtech.jts.algorithm.locate.PointOnGeometryLocator;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.CoordinateSequence;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.GeometryComponentFilter;
import org.locationtech.jts.geom.LineString;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.Location;
import org.locationtech.jts.geom.Point;
import org.locationtech.jts.geom.Polygon;
import org.locationtech.jts.geom.Polygonal;
import org.locationtech.jts.geom.util.PolygonExtracter;

import com.github.micycle1.geoblitz.HPRtreeX.DistanceToItem;

/**
 * Benchmark-only variant of PointDistanceIndex that uses a ThreadLocal
 * capturing evaluator with nearestNeighborSq instead of nearestDistanceSq.
 * <p>
 * Computes distances from query points ({@link Coordinate}s) to the nearest
 * indexed distance target extracted from one or two input geometries, using a
 * spatial index for fast repeated queries against static geometries.
 * <p>
 * Distance targets are extracted as:
 * </p>
 * <ul>
 * <li><b>Linear components</b> ({@link LineString}s), indexed as polyline
 * facets, and</li>
 * <li><b>Point components</b> ({@link Point}s), indexed as singleton
 * targets.</li>
 * </ul>
 *
 * <p>
 * Each {@code LineString} is partitioned into contiguous “facets” (polyline
 * chunks) of up to {@code N} coordinates ({@code N-1} segments). Facets store
 * their segments as packed primitive data ({@code [bx, by, dx, dy, 1/len]} per
 * segment) so the distance kernel needs no allocation, division, square root
 * or {@link Coordinate} dereferencing. Facets are indexed in an
 * {@link HPRtreeX} by envelope; zero-length segments are dropped at build
 * time.
 * </p>
 *
 * <p>
 * Point items participate in nearest-distance queries, but do not affect
 * signed-distance classification.
 * </p>
 *
 * <h2>Signed vs unsigned distance</h2>
 * <ul>
 * <li>If a polygonal {@code boundary} is provided <em>and</em> a
 * {@link PointOnGeometryLocator} is enabled, {@link #distance(Coordinate)}
 * returns a <b>signed</b> distance: negative for points in the
 * {@link Location#EXTERIOR} of the sign geometry, and positive/zero for
 * {@link Location#INTERIOR}/{@link Location#BOUNDARY}.</li>
 * <li>{@link #unsignedDistance(Coordinate)} always returns a non-negative
 * distance.</li>
 * </ul>
 *
 * <h2>Inputs</h2>
 * <ul>
 * <li>{@code boundary}: must be {@link Polygonal} (Polygon/MultiPolygon) or a
 * {@link LinearRing}. Its linear components are used as distance targets (e.g.,
 * polygon rings). Additionally, it may be used to determine the sign of
 * {@link #distance(Coordinate)}.</li>
 * <li>{@code obstacles}: may be any {@link Geometry}. Its linear components
 * (LineStrings) and point components (Points/MultiPoints) are extracted and
 * used as distance targets.</li>
 * </ul>
 * Either {@code boundary} or {@code obstacles} may be {@code null}, but not
 * both.
 *
 * @author Michael Carleton
 */
class PointDistanceIndexQueryEval {

	private static final int DEFAULT_FACET_COORD_COUNT = 8;

	/**
	 * Five doubles per segment: {@code [endX, endY, deltaX, deltaY, inverseLength]}.
	 */
	private static final int STRIDE = 5;


	private final PointOnGeometryLocator boundaryLocator; // nullable

	/*
	 * At most one representation is populated: tree != null for multiple facets,
	 * singleton != null for exactly one facet, both null for an empty index.
	 */
	private final HPRtreeX<Facet> tree;
	private final Facet singleton;

	/**
	 * Constructs an index using only a boundary geometry.
	 * <p>
	 * If {@code boundary} is non-null, signed distance is enabled using an
	 * {@link YStripesPointInAreaLocator}. Facet size defaults to
	 * {@value #DEFAULT_FACET_COORD_COUNT} coordinates.
	 * </p>
	 *
	 * @param boundary polygonal boundary used both as a distance target (via its
	 *                 rings) and to determine the sign of
	 *                 {@link #distance(Coordinate)}
	 * @throws IllegalArgumentException if {@code boundary} is non-polygonal
	 */
	public PointDistanceIndexQueryEval(Geometry boundary) {
		this(boundary, null, DEFAULT_FACET_COORD_COUNT);
	}

	/**
	 * Constructs an index from a boundary and an obstacles geometry.
	 * <p>
	 * If {@code boundary} is non-null, signed distance is enabled using an
	 * {@link YStripesPointInAreaLocator}. Facet size defaults to
	 * {@value #DEFAULT_FACET_COORD_COUNT} coordinates.
	 * </p>
	 *
	 * @param boundary  polygonal boundary used for distance targets and
	 *                  (optionally) sign
	 * @param obstacles any geometry; linear and point components are used as
	 *                  distance targets
	 * @throws IllegalArgumentException if both inputs are {@code null}
	 * @throws IllegalArgumentException if {@code boundary} is non-polygonal
	 */
	public PointDistanceIndexQueryEval(Geometry boundary, Geometry obstacles) {
		this(boundary, obstacles, DEFAULT_FACET_COORD_COUNT);
	}

	/**
	 * Constructs an index from a boundary and/or obstacles geometry, using an
	 * explicit facet size.
	 * <p>
	 * If {@code boundary} is non-null, signed distance is enabled using an
	 * {@link YStripesPointInAreaLocator}.
	 * </p>
	 *
	 * @param boundary        polygonal boundary used for distance targets and
	 *                        (optionally) sign
	 * @param obstacles       any geometry; linear and point components are used
	 *                        as distance targets
	 * @param facetCoordCount number of coordinates per facet (must be {@code >= 2})
	 * @throws IllegalArgumentException if both inputs are {@code null}
	 * @throws IllegalArgumentException if {@code boundary} is non-polygonal
	 * @throws IllegalArgumentException if {@code facetCoordCount < 2}
	 */
	public PointDistanceIndexQueryEval(Geometry boundary, Geometry obstacles, int facetCoordCount) {
		this(boundary, createBoundaryLocator(boundary, obstacles, facetCoordCount), obstacles, facetCoordCount);
	}

	/**
	 * Constructs an index with an explicitly supplied boundary locator.
	 * <p>
	 * Passing a null {@code boundaryLocator} disables signed distance even if
	 * {@code boundary} is non-null, causing {@link #distance(Coordinate)} to behave
	 * like {@link #unsignedDistance(Coordinate)}.
	 * </p>
	 *
	 * @param boundary        polygonal boundary used for distance targets and
	 *                        (optionally) sign
	 * @param boundaryLocator locator used to compute sign; may be null to disable
	 *                        signed distance
	 * @param obstacles       any geometry; linear and point components are used
	 *                        as distance targets
	 * @param facetCoordCount number of coordinates per facet (must be {@code >= 2})
	 * @throws IllegalArgumentException if both inputs are {@code null}
	 * @throws IllegalArgumentException if {@code boundary} is non-polygonal
	 * @throws IllegalArgumentException if {@code facetCoordCount < 2}
	 */
	public PointDistanceIndexQueryEval(Geometry boundary, PointOnGeometryLocator boundaryLocator, Geometry obstacles, int facetCoordCount) {
		validate(boundary, obstacles, facetCoordCount);

		this.boundaryLocator = boundaryLocator;

		Builder builder = new Builder(facetCoordCount);
		if (boundary != null) {
			boundary.apply(builder);
		}
		if (obstacles != null) {
			obstacles.apply(builder);
		}
		if (builder.tree != null) {
			builder.tree.build();
		}

		this.tree = builder.tree;
		this.singleton = builder.first;
	}

	/**
	 * Returns the (optionally) signed distance from the query coordinate to the
	 * nearest indexed distance target.
	 * <ul>
	 * <li>If {@code boundaryLocator} is present: negative means the point is
	 * outside the boundary.</li>
	 * <li>If {@code boundaryLocator} is absent: this equals
	 * {@link #unsignedDistance(Coordinate)}.</li>
	 * </ul>
	 *
	 * @param p query coordinate
	 * @return signed distance, unsigned distance, or {@link Double#NaN} if no
	 *         targets exist
	 */
	public double distance(Coordinate p) {
		final double d = unsignedDistance(p);
		final PointOnGeometryLocator locator = boundaryLocator;
		if (locator == null) {
			return d;
		}
		return locator.locate(p) == Location.EXTERIOR ? -d : d; // INTERIOR/BOUNDARY => positive/0
	}

	/**
	 * Convenience overload of {@link #distance(Coordinate)}.
	 *
	 * @param x query x
	 * @param y query y
	 * @return signed distance, unsigned distance, or {@link Double#NaN} if no
	 *         targets exist
	 */
	public double distance(double x, double y) {
		return distance(new Coordinate(x, y));
	}

	/**
	 * Returns the non-negative distance from the query coordinate to the nearest
	 * indexed distance target.
	 *
	 * @param p query coordinate
	 * @return distance {@code >= 0}, or {@link Double#NaN} if no targets exist
	 */
	public double unsignedDistance(Coordinate p) {
		final HPRtreeX<Facet> t = tree;
		if (t == null) {
			final Facet f = singleton;
			return f == null ? Double.NaN : Math.sqrt(f.distanceSq(p.x, p.y));
		}
		return QUERY.get().distance(t, p);
	}

	/**
	 * Convenience overload of {@link #unsignedDistance(Coordinate)}.
	 *
	 * @param x query x
	 * @param y query y
	 * @return distance {@code >= 0}, or {@link Double#NaN} if no targets exist
	 */
	public double unsignedDistance(double x, double y) {
		final HPRtreeX<Facet> t = tree;
		if (t == null) {
			final Facet f = singleton;
			return f == null ? Double.NaN : Math.sqrt(f.distanceSq(x, y));
		}
		final Query q = QUERY.get();
		q.coordinate.x = x;
		q.coordinate.y = y;
		return q.distance(t, q.coordinate);
	}

	private static final ThreadLocal<Query> QUERY = ThreadLocal.withInitial(Query::new);

	private static final class Query {
		final Coordinate coordinate = new Coordinate();
		private double bestSq;
		private Facet bestFacet;
		private final DistanceToItem<Facet> evaluator = (p, facet) -> {
			final double d2 = facet.distanceSq(p.x, p.y);
			if (d2 < bestSq) {
				bestSq = d2;
				bestFacet = facet;
			}
			return d2;
		};

		double distance(HPRtreeX<Facet> tree, Coordinate p) {
			bestSq = Double.POSITIVE_INFINITY;
			bestFacet = null;
			try {
				final Facet nearest = tree.nearestNeighborSq(p, evaluator);
				if (nearest == null) {
					return Double.NaN;
				}
				final double d2 = nearest == bestFacet ? bestSq : nearest.distanceSq(p.x, p.y);
				return Math.sqrt(d2);
			} finally {
				bestFacet = null;
			}
		}
	}

	/*
	 * Index construction
	 */

	private static final class Builder implements GeometryComponentFilter {

		private final int step;

		private HPRtreeX<Facet> tree;

		// Tree allocation is delayed until a second facet is encountered.
		private Facet first;
		private Envelope firstEnvelope;

		Builder(int facetCoordCount) {
			step = facetCoordCount - 1;
		}

		@Override
		public void filter(Geometry geometry) {
			if (geometry instanceof LineString) {
				addLine(((LineString) geometry).getCoordinateSequence());
			} else if (geometry instanceof Point) {
				addPoint((Point) geometry);
			}
		}

		private void addPoint(Point point) {
			if (point.isEmpty()) {
				return;
			}
			final CoordinateSequence cs = point.getCoordinateSequence();
			final double x = cs.getX(0);
			final double y = cs.getY(0);
			insert(new Envelope(x, x, y, y), new Facet(x, y, null));
		}

		private void addLine(CoordinateSequence cs) {
			final int last = cs.size() - 1;
			if (last < 1) {
				return;
			}

			double ax = cs.getX(0);
			double ay = cs.getY(0);

			int start = 0;
			while (start < last) {
				final int count = Math.min(step, last - start);
				final int end = start + count;

				final double startX = ax;
				final double startY = ay;

				double minX = ax;
				double minY = ay;
				double maxX = ax;
				double maxY = ay;

				final double[] segments = new double[Math.multiplyExact(count, STRIDE)];
				int offset = 0;

				for (int i = start + 1; i <= end; i++) {
					final double bx = cs.getX(i);
					final double by = cs.getY(i);

					double dx = bx - ax;
					double dy = by - ay;

					// Remove degenerate segments during construction.
					if (dx == 0.0 && dy == 0.0) {
						continue;
					}

					if (bx < minX) {
						minX = bx;
					} else if (bx > maxX) {
						maxX = bx;
					}
					if (by < minY) {
						minY = by;
					} else if (by > maxY) {
						maxY = by;
					}

					double lenSq = dx * dx + dy * dy;

					/*
					 * Rescale unusually large or small vectors to avoid overflow/underflow when
					 * computing their length. Positive uniform scaling does not change the
					 * direction or endpoint projection tests.
					 */
					if (lenSq < Double.MIN_NORMAL || !Double.isFinite(lenSq)) {
						if (!Double.isFinite(dx) || !Double.isFinite(dy)) {
							dx = bx * 0.5 - ax * 0.5;
							dy = by * 0.5 - ay * 0.5;
						}
						final int exponent = Math.getExponent(Math.max(Math.abs(dx), Math.abs(dy)));
						dx = Math.scalb(dx, -exponent);
						dy = Math.scalb(dy, -exponent);
						lenSq = dx * dx + dy * dy;
					}

					segments[offset++] = bx;
					segments[offset++] = by;
					segments[offset++] = dx;
					segments[offset++] = dy;
					segments[offset++] = 1.0 / Math.sqrt(lenSq);

					ax = bx;
					ay = by;
				}

				if (offset != 0) {
					final double[] packed = offset == segments.length ? segments : Arrays.copyOf(segments, offset);
					insert(new Envelope(minX, maxX, minY, maxY), new Facet(startX, startY, packed));
				}

				start = end;
			}
		}

		private void insert(Envelope envelope, Facet facet) {
			if (tree == null) {
				if (first == null) {
					first = facet;
					firstEnvelope = envelope;
					return;
				}
				tree = new HPRtreeX<>();
				tree.insert(firstEnvelope, first);
				first = null;
				firstEnvelope = null;
			}
			tree.insert(envelope, facet);
		}
	}

	/*
	 * Packed distance kernel
	 */

	private static final class Facet {

		/** First vertex, or the coordinate of a point target. */
		private final double x;
		private final double y;

		/** Null for a point target; otherwise {@code [bx, by, dx, dy, invLen, ...]}. */
		private final double[] segments;

		Facet(double x, double y, double[] segments) {
			this.x = x;
			this.y = y;
			this.segments = segments;
		}

		/**
		 * Euclidean point-to-facet distance squared. No allocation, division or
		 * square roots.
		 */
		double distanceSq(double px, double py) {
			final double[] s = segments;

			// u = P - A
			double ux = px - x;
			double uy = py - y;

			if (s == null) { // point target
				return ux * ux + uy * uy;
			}

			double minSq = Double.POSITIVE_INFINITY;

			for (int i = 0; i < s.length; i += STRIDE) {
				// v = P - B, d = B - A
				final double vx = px - s[i];
				final double vy = py - s[i + 1];
				final double dx = s[i + 2];
				final double dy = s[i + 3];

				final double d2;
				if (ux * dx + uy * dy <= 0.0) {
					d2 = ux * ux + uy * uy; // closest point is A
				} else if (vx * dx + vy * dy >= 0.0) {
					d2 = vx * vx + vy * vy; // closest point is B
				} else {
					final double dist = (ux * dy - uy * dx) * s[i + 4]; // interior
					d2 = dist * dist;
				}

				if (d2 < minSq) {
					if (d2 == 0.0) {
						return 0.0;
					}
					minSq = d2;
				}

				// Reuse P - B as P - A for the next segment.
				ux = vx;
				uy = vy;
			}

			return minSq;
		}
	}

	/*
	 * Validation and signed-distance geometry
	 */

	private static void validate(Geometry boundary, Geometry obstacles, int facetCoordCount) {
		if (boundary == null && obstacles == null) {
			throw new IllegalArgumentException("Either boundary or obstacles must be non-null");
		}
		if (boundary != null && !(boundary instanceof Polygonal) && !(boundary instanceof LinearRing)) {
			throw new IllegalArgumentException("boundary must be Polygon/MultiPolygon or a LinearRing");
		}
		if (facetCoordCount < 2) {
			throw new IllegalArgumentException("facetCoordCount must be >= 2");
		}
	}

	private static PointOnGeometryLocator createBoundaryLocator(Geometry boundary, Geometry obstacles, int facetCoordCount) {
		validate(boundary, obstacles, facetCoordCount);
		if (boundary == null) {
			return null;
		}
		return new YStripesPointInAreaLocator(buildSignGeometry(boundary, obstacles));
	}

	private static Geometry buildSignGeometry(Geometry boundary, Geometry obstacles) {
		final Geometry area = boundary instanceof LinearRing ? boundary.getFactory().createPolygon((LinearRing) boundary) : boundary;

		if (obstacles == null || obstacles.isEmpty() || obstacles.getDimension() < 2) {
			return area;
		}
		if (!area.getEnvelopeInternal().intersects(obstacles.getEnvelopeInternal())) {
			return area;
		}

		final Geometry obstacleArea = extractPolygonal(obstacles);
		if (obstacleArea == null || obstacleArea.isEmpty()) {
			return area;
		}
		return area.difference(obstacleArea);
	}

	private static Geometry extractPolygonal(Geometry geometry) {
		if (geometry instanceof Polygonal) {
			return geometry;
		}

		@SuppressWarnings("unchecked")
		final List<Polygon> polygons = PolygonExtracter.getPolygons(geometry);
		if (polygons.isEmpty()) {
			return null;
		}
		if (polygons.size() == 1) {
			return polygons.get(0);
		}
		return geometry.getFactory().buildGeometry(polygons);
	}
}
