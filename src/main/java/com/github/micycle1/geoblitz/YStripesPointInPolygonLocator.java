package com.github.micycle1.geoblitz;

import java.util.Arrays;

import org.locationtech.jts.algorithm.CGAlgorithmsDD;
import org.locationtech.jts.algorithm.locate.PointOnGeometryLocator;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.CoordinateSequence;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.Location;
import org.locationtech.jts.geom.Polygon;

/**
 * Fast point-in-polygon locator using Y-stripes.
 * <p>
 * The YStripes structure partitions the bounding box of a polygon into
 * horizontal "stripes". Each stripe stores the polygon segments that intersect
 * it. This allows for O(1) lookup of potentially intersecting segments for any
 * given Y-coordinate, drastically reducing the number of segments that need to
 * be checked for a point-in-polygon test.
 * <p>
 * The number of stripes per ring is chosen from the ring's <i>vertical
 * complexity</i> (total vertical extent of its segments divided by its height),
 * which bounds the size of the index for vertically oscillating rings. When a
 * polygon has many holes, the holes are themselves indexed by Y-stripes over
 * their envelopes.
 * <p>
 * For more details, see the <a href=
 * "https://github.com/tidwall/tg/blob/main/docs/POLYGON_INDEXING.md#ystripes">
 * YStripes: Polygon Indexing in 'tg' Library</a>.
 * <p>
 * Instances are immutable and safe for concurrent use.
 *
 * @author Michael Carleton
 */
final class YStripesPointInPolygonLocator implements PointOnGeometryLocator {

	/** Maximum number of stripes per ring. */
	private static final int MAX_STRIPES = 65_536;
	/** Rings with at most this many segments are scanned directly (one stripe). */
	private static final int SMALL_RING_SEGS = 8;
	/**
	 * Target number of additional segment-stripe mappings per segment; trades
	 * index size against candidates per query.
	 */
	private static final double MAPPING_BUDGET = 4.0;
	/** Polygons with at least this many holes get a Y-stripe index over holes. */
	private static final int HOLE_INDEX_THRESHOLD = 8;

	/** Null when the polygon is empty. */
	private final RingIndex shell;
	private final RingIndex[] holes;

	// Optional Y-stripe index over hole envelopes (null when few holes).
	private final double holesMinY, holesMaxY, holeStripeScale;
	private final int holeLastStripe;
	private final int[] holeOffsets;
	private final RingIndex[] holeEntries;

	YStripesPointInPolygonLocator(Polygon polygon) {
		if (polygon == null) {
			throw new IllegalArgumentException("polygon is null");
		}
		shell = polygon.isEmpty() ? null : RingIndex.build(polygon.getExteriorRing());
		int nHoles = 0;
		RingIndex[] hs = new RingIndex[shell == null ? 0 : polygon.getNumInteriorRing()];
		for (int i = 0; i < hs.length; i++) {
			RingIndex h = RingIndex.build(polygon.getInteriorRingN(i));
			if (h != null) {
				hs[nHoles++] = h;
			}
		}
		holes = nHoles == hs.length ? hs : Arrays.copyOf(hs, nHoles);

		if (holes.length < HOLE_INDEX_THRESHOLD) {
			holesMinY = holesMaxY = holeStripeScale = 0;
			holeLastStripe = 0;
			holeOffsets = null;
			holeEntries = null;
			return;
		}

		double minY = Double.POSITIVE_INFINITY, maxY = Double.NEGATIVE_INFINITY, totalDy = 0;
		for (RingIndex h : holes) {
			minY = Math.min(minY, h.minY);
			maxY = Math.max(maxY, h.maxY);
			totalDy += h.maxY - h.minY;
		}
		final int nStripes = chooseStripeCount(holes.length, maxY - minY, totalDy);
		final double scale = maxY > minY ? nStripes / (maxY - minY) : 0.0;
		final int last = nStripes - 1;

		final int[] lo = new int[holes.length], hi = new int[holes.length];
		for (int i = 0; i < holes.length; i++) {
			lo[i] = stripe(holes[i].minY, minY, scale, last);
			hi[i] = stripe(holes[i].maxY, minY, scale, last);
		}
		final int[] offsets = new int[nStripes + 1];
		final int[] idx = buildCsr(lo, hi, holes.length, nStripes, offsets);
		final RingIndex[] entries = new RingIndex[idx.length];
		for (int p = 0; p < idx.length; p++) {
			entries[p] = holes[idx[p]];
		}

		holesMinY = minY;
		holesMaxY = maxY;
		holeStripeScale = scale;
		holeLastStripe = last;
		holeOffsets = offsets;
		holeEntries = entries;
	}

	/**
	 * Determines the {@link Location} of a point in a {@link Polygon}.
	 *
	 * @param p the point to test
	 * @return the location of the point in the geometry
	 */
	@Override
	public int locate(Coordinate p) {
		return locate(p.x, p.y);
	}

	/**
	 * Determines the {@link Location} of a point in a {@link Polygon}.
	 *
	 * @param x the x-coordinate of the point to test
	 * @param y the y-coordinate of the point to test
	 * @return the location of the point in the geometry
	 */
	int locate(double x, double y) {
		if (shell == null || !shell.coversPointFast(x, y)) {
			return Location.EXTERIOR;
		}
		return locateInEnvelope(x, y);
	}

	/**
	 * Locates a point already known to lie within the polygon's envelope
	 * (inclusive), skipping the envelope test. For use by spatial indexes that have
	 * already tested the polygon envelope.
	 *
	 * @param x the x-coordinate of the point to test
	 * @param y the y-coordinate of the point to test
	 * @return the location of the point in the polygon
	 */
	int locateInEnvelope(double x, double y) {
		if (shell == null) {
			return Location.EXTERIOR;
		}
		int loc = shell.locateYStripes(x, y);
		if (loc != Location.INTERIOR) {
			return loc; // BOUNDARY or EXTERIOR
		}

		// inside the shell, but might be in a hole
		if (holeOffsets == null) {
			for (RingIndex hole : holes) {
				if (hole.coversPointFast(x, y)) {
					int hLoc = hole.locateYStripes(x, y);
					if (hLoc != Location.EXTERIOR) {
						return hLoc == Location.BOUNDARY ? Location.BOUNDARY : Location.EXTERIOR;
					}
				}
			}
			return Location.INTERIOR;
		}

		if (y < holesMinY || y > holesMaxY) {
			return Location.INTERIOR;
		}
		final int s = stripe(y, holesMinY, holeStripeScale, holeLastStripe);
		final int end = holeOffsets[s + 1];
		for (int p = holeOffsets[s]; p < end; p++) {
			final RingIndex hole = holeEntries[p];
			if (hole.coversPointFast(x, y)) {
				int hLoc = hole.locateYStripes(x, y);
				if (hLoc != Location.EXTERIOR) {
					return hLoc == Location.BOUNDARY ? Location.BOUNDARY : Location.EXTERIOR;
				}
			}
		}
		return Location.INTERIOR;
	}

	/**
	 * Maps a Y-coordinate to a stripe. Used identically at construction and
	 * lookup, so a value always maps to the same stripe. Assumes
	 * {@code y >= minY}.
	 */
	private static int stripe(double y, double minY, double scale, int lastStripe) {
		return Math.min((int) ((y - minY) * scale), lastStripe);
	}

	/**
	 * Chooses a stripe count such that the expected number of item-stripe mappings
	 * (approx. {@code n + stripes * V}, where V is the vertical complexity
	 * {@code totalDy / height}) stays within {@code n * (1 + MAPPING_BUDGET)}.
	 */
	private static int chooseStripeCount(int n, double height, double totalDy) {
		if (!(height > 0) || n <= SMALL_RING_SEGS) {
			return 1;
		}
		final double verticalComplexity = Math.max(1.0, totalDy / height);
		final double stripes = MAPPING_BUDGET * n / verticalComplexity;
		return (int) Math.max(1, Math.min(Math.min(n, MAX_STRIPES), stripes));
	}

	/**
	 * Builds a compressed-sparse-row mapping from stripes to items, where item
	 * {@code i} spans stripes {@code [lo[i], hi[i]]}. Uses a difference array for
	 * the counting pass.
	 *
	 * @param offsets output, length {@code nStripes + 1}; stripe {@code s} owns
	 *                entries {@code [offsets[s], offsets[s+1])}
	 * @return item indices, grouped by stripe
	 */
	private static int[] buildCsr(int[] lo, int[] hi, int n, int nStripes, int[] offsets) {
		final int[] cursor = new int[nStripes + 1];
		for (int i = 0; i < n; i++) {
			cursor[lo[i]]++;
			cursor[hi[i] + 1]--;
		}
		int active = 0, total = 0;
		for (int s = 0; s < nStripes; s++) {
			active += cursor[s];
			offsets[s] = total;
			cursor[s] = total;
			total = Math.addExact(total, active);
		}
		offsets[nStripes] = total;

		final int[] idx = new int[total];
		for (int i = 0; i < n; i++) {
			for (int s = lo[i], h = hi[i]; s <= h; s++) {
				idx[cursor[s]++] = i;
			}
		}
		return idx;
	}

	/**
	 * Per-ring Y-stripe index. Segments are stored with their endpoints ordered
	 * by ascending Y, packed as {@code [yLo, yHi, xLo, xHi]}.
	 */
	private static final class RingIndex {
		final double minX, minY, maxX, maxY;
		final double stripeScale;
		final int lastStripe;
		/** Length {@code nStripes + 1}. */
		final int[] stripeOffsets;
		/** Offsets into {@link #segs} (segment number * 4), grouped by stripe. */
		final int[] segIndex;
		/** Packed normalized segments {@code [yLo, yHi, xLo, xHi]*}. */
		final double[] segs;

		private RingIndex(double minX, double minY, double maxX, double maxY, double stripeScale, int lastStripe, int[] stripeOffsets, int[] segIndex,
				double[] segs) {
			this.minX = minX;
			this.minY = minY;
			this.maxX = maxX;
			this.maxY = maxY;
			this.stripeScale = stripeScale;
			this.lastStripe = lastStripe;
			this.stripeOffsets = stripeOffsets;
			this.segIndex = segIndex;
			this.segs = segs;
		}

		/**
		 * @return the ring index, or null if the ring is empty
		 */
		static RingIndex build(LinearRing ring) {
			final CoordinateSequence seq = ring.getCoordinateSequence();
			final int n = seq.size();
			if (n < 2) {
				return null;
			}

			final double[] segs = new double[(n - 1) * 4];
			double minX = Double.POSITIVE_INFINITY, minY = Double.POSITIVE_INFINITY;
			double maxX = Double.NEGATIVE_INFINITY, maxY = Double.NEGATIVE_INFINITY;
			double totalDy = 0;
			int nSegs = 0;

			double ax = seq.getX(0), ay = seq.getY(0);
			for (int i = 1; i < n; i++) {
				final double bx = seq.getX(i), by = seq.getY(i);
				minX = Math.min(minX, bx);
				maxX = Math.max(maxX, bx);
				minY = Math.min(minY, by);
				maxY = Math.max(maxY, by);
				if (ax != bx || ay != by) { // skip zero-length segments
					final int j = nSegs++ << 2;
					if (ay <= by) {
						segs[j] = ay;
						segs[j + 1] = by;
						segs[j + 2] = ax;
						segs[j + 3] = bx;
					} else {
						segs[j] = by;
						segs[j + 1] = ay;
						segs[j + 2] = bx;
						segs[j + 3] = ax;
					}
					totalDy += Math.abs(by - ay);
				}
				ax = bx;
				ay = by;
			}
			// include the first vertex (normally equal to the last, for closed rings)
			minX = Math.min(minX, seq.getX(0));
			maxX = Math.max(maxX, seq.getX(0));
			minY = Math.min(minY, seq.getY(0));
			maxY = Math.max(maxY, seq.getY(0));

			final int nStripes = chooseStripeCount(nSegs, maxY - minY, totalDy);
			final double scale = maxY > minY ? nStripes / (maxY - minY) : 0.0;
			final int last = nStripes - 1;

			final int[] offsets = new int[nStripes + 1];
			final int[] segIndex;
			if (nStripes == 1) {
				offsets[1] = nSegs;
				segIndex = new int[nSegs];
				for (int i = 0; i < nSegs; i++) {
					segIndex[i] = i << 2;
				}
			} else {
				final int[] lo = new int[nSegs], hi = new int[nSegs];
				for (int i = 0; i < nSegs; i++) {
					lo[i] = stripe(segs[i << 2], minY, scale, last);
					hi[i] = stripe(segs[(i << 2) + 1], minY, scale, last);
				}
				segIndex = buildCsr(lo, hi, nSegs, nStripes, offsets);
				for (int p = 0; p < segIndex.length; p++) {
					segIndex[p] <<= 2;
				}
			}

			return new RingIndex(minX, minY, maxX, maxY, scale, last, offsets, segIndex, nSegs * 4 == segs.length ? segs : Arrays.copyOf(segs, nSegs * 4));
		}

		/**
		 * Fast envelope check against the ring's bounding box.
		 */
		boolean coversPointFast(double x, double y) {
			return !(y < minY || y > maxY || x < minX || x > maxX);
		}

		/**
		 * Locates a point relative to the ring using Y-stripe lookup and ray crossing
		 * (even-odd parity, half-open {@code yLo <= py < yHi} crossing rule). Assumes
		 * the point lies within the ring's envelope.
		 */
		int locateYStripes(double px, double py) {
			final int s = stripe(py, minY, stripeScale, lastStripe);
			final int end = stripeOffsets[s + 1];
			final int[] segIndex = this.segIndex;
			final double[] segs = this.segs;

			boolean inside = false;
			for (int p = stripeOffsets[s]; p < end; p++) {
				final int j = segIndex[p];
				final double ay = segs[j];
				final double by = segs[j + 1];

				// outside the segment's inclusive Y range
				if (py < ay || py > by) {
					continue;
				}

				final double ax = segs[j + 2];
				final double bx = segs[j + 3];

				// entire segment lies strictly left of the point
				if (px > ax && px > bx) {
					continue;
				}

				// upper endpoint is excluded from crossing parity; also handles horizontal
				// segments
				if (py == by) {
					if (px == bx || (ay == by && (px >= ax || px >= bx))) {
						return Location.BOUNDARY;
					}
					continue;
				}

				// entire segment lies strictly right of the point (Y-straddle guaranteed)
				if (px < ax && px < bx) {
					inside = !inside;
					continue;
				}

				// vertical segment: point must be on it
				if (ax == bx) {
					return Location.BOUNDARY;
				}

				// lower endpoint
				if (py == ay && px == ax) {
					return Location.BOUNDARY;
				}

				// point lies within the segment's bounding box: robust orientation
				final int orient = CGAlgorithmsDD.orientationIndex(ax, ay, bx, by, px, py);
				if (orient == 0) {
					return Location.BOUNDARY;
				}
				if (orient > 0) {
					inside = !inside;
				}
			}

			return inside ? Location.INTERIOR : Location.EXTERIOR;
		}
	}
}
