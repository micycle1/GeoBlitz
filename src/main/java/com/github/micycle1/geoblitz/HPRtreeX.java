package com.github.micycle1.geoblitz;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.index.hprtree.HPRtree;
import org.locationtech.jts.shape.fractal.HilbertCode;
import org.locationtech.jts.util.IntArrayList;

/**
 * Improves the original JTS {@link HPRtree} implementation with eXtended
 * features:
 * <ul>
 * <li>Generics support so the tree can store arbitrary user objects of type
 * {@code T}.</li>
 * <li>Support for an <em>early-exit</em> item visitor to terminate spatial
 * queries as soon as a condition is satisfied.</li>
 * <li>Efficient nearest-neighbor search using a best-first traversal with
 * bounding-box pruning.</li>
 * <li>Efficient range query search.</li>
 * </ul>
 * <p>
 * Thread-safety notes:
 * <ul>
 * <li>{@link #build()} is idempotent and uses internal synchronization so it is
 * safe to call concurrently; the index will be prepared once.</li>
 * <li>After the index is built, read/query operations are safe (no
 * modifications are performed, and traversal keeps no shared state). However,
 * concurrent calls that attempt to insert after a build will throw an
 * exception.</li>
 * <li>Queries are reentrant: a visitor or distance callback may itself query
 * the same tree.</li>
 * </ul>
 *
 * @param <T> the type of the items stored in the tree
 */
public class HPRtreeX<T> {

	private static final int ENV_SIZE = 4;
	private static final int HILBERT_LEVEL = 12;
	private static final int DEFAULT_NODE_CAPACITY = 16;
	/** Largest item count whose bounds fit in a single {@code double[]}. */
	private static final int MAX_ITEMS = (Integer.MAX_VALUE - 8) / ENV_SIZE;

	private final int nodeCapacity;
	private int numItems = 0;
	private final Envelope totalExtent = new Envelope();
	private int[] layerStartIndex;
	private double[] nodeBounds;
	/**
	 * Item bounds as {@code [minX, minY, maxX, maxY]*}. Before the build this is a
	 * growable buffer in insertion order; afterwards it is exactly sized and in
	 * Hilbert order.
	 */
	private double[] itemBounds = new double[ENV_SIZE * 16];
	private Object[] itemValues = new Object[16]; // Java cannot create a generic array of T
	private volatile boolean isBuilt = false;
	private final ThreadLocal<Scratch> tlsScratch = ThreadLocal.withInitial(() -> new Scratch(64, 64));

	/**
	 * Creates a new index using the default node capacity.
	 *
	 * <p>
	 * The default node capacity is {@code DEFAULT_NODE_CAPACITY}. Newly created
	 * trees are initially empty and buffer inserted items in memory until the tree
	 * is built (explicitly by calling {@link #build()} or implicitly when
	 * performing a query).
	 * </p>
	 */
	public HPRtreeX() {
		this(DEFAULT_NODE_CAPACITY);
	}

	/**
	 * Creates a new index with the specified node capacity.
	 *
	 * @param nodeCapacity the number of children stored per internal node (controls
	 *                     tree fanout and memory layout). Must be at least 2.
	 *                     Larger values generally produce shallower trees but
	 *                     increase the per-node scan cost.
	 * @throws IllegalArgumentException if {@code nodeCapacity < 2}
	 */
	public HPRtreeX(int nodeCapacity) {
		if (nodeCapacity < 2) {
			throw new IllegalArgumentException("Node capacity must be at least 2");
		}
		this.nodeCapacity = nodeCapacity;
	}

	/**
	 * Returns the number of items that have been inserted into this tree.
	 *
	 * <p>
	 * This count includes items that have been added but not yet bulk-loaded into
	 * the internal arrays (i.e. before {@link #build()} is called).
	 * </p>
	 *
	 * @return the number of inserted items
	 */
	public int size() {
		return numItems;
	}

	/**
	 * Inserts an item with its bounding envelope into the tree's insertion buffer.
	 *
	 * <p>
	 * Items may be inserted only until the index is built. Calling this method
	 * after {@link #build()} has been invoked will throw an
	 * {@link IllegalStateException}.
	 * </p>
	 *
	 * @param itemEnv the axis-aligned bounding envelope of the item (must not be
	 *                {@code null})
	 * @param item    the item to store
	 * @throws IllegalStateException if called after the tree has been built
	 */
	public void insert(Envelope itemEnv, T item) {
		if (isBuilt) {
			throw new IllegalStateException("Cannot insert items after tree is built.");
		}
		final int i = numItems;
		if (i == itemValues.length) {
			// doubling keeps the number of (large-array) reallocations low
			final int cap = (int) Math.min(MAX_ITEMS, Math.max(16L, (long) i << 1));
			if (cap == i) {
				throw new IllegalStateException("Too many items: " + i);
			}
			itemValues = Arrays.copyOf(itemValues, cap);
			itemBounds = Arrays.copyOf(itemBounds, cap * ENV_SIZE);
		}
		final int o = i * ENV_SIZE;
		itemBounds[o] = itemEnv.getMinX();
		itemBounds[o + 1] = itemEnv.getMinY();
		itemBounds[o + 2] = itemEnv.getMaxX();
		itemBounds[o + 3] = itemEnv.getMaxY();
		itemValues[i] = item;
		numItems = i + 1;
		totalExtent.expandToInclude(itemEnv);
	}

	/**
	 * Returns a list of items whose envelopes intersect the supplied search
	 * envelope.
	 *
	 * <p>
	 * The returned list contains all items that intersect {@code searchEnv}. The
	 * order of items in the returned list follows the internal node/item ordering
	 * (Hilbert-ordered blocks), but is not otherwise guaranteed.
	 * </p>
	 *
	 * <p>
	 * Calling this method will build the index if it has not already been built.
	 * </p>
	 *
	 * @param searchEnv the query envelope
	 * @return a list of matching items; an empty list if no items intersect
	 *         {@code searchEnv}
	 */
	public List<T> query(Envelope searchEnv) {
		final List<T> result = new ArrayList<>();
		query(searchEnv, result::add);
		return result;
	}

	/**
	 * Visits all items whose envelopes intersect the supplied {@code searchEnv},
	 * invoking the provided {@code visitor} for each matching item.
	 *
	 * <p>
	 * Visiting order follows the internal node traversal order. The visitor may
	 * return {@code false} to request early termination of the traversal; in that
	 * case no further items will be visited.
	 * </p>
	 *
	 * <p>
	 * This method will build the index if it has not already been built.
	 * </p>
	 *
	 * @param searchEnv the envelope to search
	 * @param visitor   a callback invoked for each matching item; returning
	 *                  {@code false} signals that the traversal should stop
	 *                  immediately
	 */
	public void query(Envelope searchEnv, ItemVisitor<T> visitor) {
		build();
		if (!totalExtent.intersects(searchEnv)) {
			return;
		}
		if (layerStartIndex == null) {
			queryItems(0, searchEnv, visitor);
		} else {
			queryNodes(layerStartIndex.length - 2, 0, searchEnv, visitor);
		}
	}

	/**
	 * Evaluates the items whose envelopes contain the point {@code (x, y)},
	 * returning the minimum of {@code initialValue} and all evaluated results.
	 * <p>
	 * Traversal terminates as soon as {@code lowerBound} is reached; evaluators
	 * must not return a value below {@code lowerBound}. The traversal itself
	 * performs no heap allocation.
	 *
	 * @param x            point x-coordinate
	 * @param y            point y-coordinate
	 * @param evaluator    function applied to each item whose envelope contains the
	 *                     point
	 * @param initialValue initial result, also returned if no items match
	 * @param lowerBound   smallest possible result
	 * @return the minimum result
	 */
	public int queryPointMin(double x, double y, PointEvaluator<? super T> evaluator, int initialValue, int lowerBound) {
		build();
		if (initialValue <= lowerBound || !totalExtent.contains(x, y)) {
			return initialValue;
		}
		if (layerStartIndex == null) {
			return queryPointItems(0, x, y, evaluator, initialValue, lowerBound);
		}
		return queryPointNodes(layerStartIndex.length - 2, 0, x, y, evaluator, initialValue, lowerBound);
	}

	/**
	 * Returns an unmodifiable list of all items in the tree, in internal (Hilbert)
	 * order. Calling this method will build the index if it has not already been
	 * built.
	 *
	 * @return an unmodifiable list of all items
	 */
	@SuppressWarnings("unchecked")
	public List<T> items() {
		build();
		return Collections.unmodifiableList(Arrays.asList((T[]) itemValues));
	}

	/**
	 * Visits the children of one node block. The highest stored layer has at most
	 * {@code nodeCapacity} nodes (the root is not stored), so it is a single block.
	 *
	 * @return false if the visitor requested termination
	 */
	private boolean queryNodes(int layer, int blockOffset, Envelope searchEnv, ItemVisitor<T> visitor) {
		final int start = layerStartIndex[layer];
		final int size = layerStartIndex[layer + 1] - start;
		final int end = Math.min(size, blockOffset + nodeCapacity * ENV_SIZE);
		final double[] bounds = nodeBounds;

		for (int off = blockOffset; off < end; off += ENV_SIZE) {
			if (!intersects(bounds, start + off, searchEnv)) {
				continue;
			}
			if (layer == 0) {
				if (!queryItems((off >>> 2) * nodeCapacity, searchEnv, visitor)) {
					return false;
				}
			} else if (!queryNodes(layer - 1, off * nodeCapacity, searchEnv, visitor)) {
				return false;
			}
		}
		return true;
	}

	/**
	 * @return false if the visitor requested termination
	 */
	@SuppressWarnings("unchecked")
	private boolean queryItems(int blockStart, Envelope searchEnv, ItemVisitor<T> visitor) {
		final int end = Math.min(blockStart + nodeCapacity, numItems);
		final double[] bounds = itemBounds;
		final Object[] values = itemValues;
		for (int i = blockStart; i < end; i++) {
			if (intersects(bounds, i << 2, searchEnv) && !visitor.visitItem((T) values[i])) {
				return false;
			}
		}
		return true;
	}

	private static boolean intersects(double[] bounds, int nodeIndex, Envelope env) {
		boolean isBeyond = (env.getMaxX() < bounds[nodeIndex]) || (env.getMaxY() < bounds[nodeIndex + 1]) || (env.getMinX() > bounds[nodeIndex + 2])
				|| (env.getMinY() > bounds[nodeIndex + 3]);
		return !isBeyond;
	}

	private int queryPointNodes(int layer, int blockOffset, double x, double y, PointEvaluator<? super T> evaluator, int best, int lowerBound) {
		final int start = layerStartIndex[layer];
		final int size = layerStartIndex[layer + 1] - start;
		final int capacity = nodeCapacity;
		final int end = Math.min(size, blockOffset + capacity * ENV_SIZE);
		final double[] bounds = nodeBounds;

		for (int off = blockOffset; off < end; off += ENV_SIZE) {
			if (!containsPoint(bounds, start + off, x, y)) {
				continue;
			}
			if (layer == 0) {
				best = queryPointItems((off >>> 2) * capacity, x, y, evaluator, best, lowerBound);
			} else {
				best = queryPointNodes(layer - 1, off * capacity, x, y, evaluator, best, lowerBound);
			}
			if (best <= lowerBound) {
				return best;
			}
		}
		return best;
	}

	@SuppressWarnings("unchecked")
	private int queryPointItems(int blockStart, double x, double y, PointEvaluator<? super T> evaluator, int best, int lowerBound) {
		final int end = Math.min(blockStart + nodeCapacity, numItems);
		final double[] bounds = itemBounds;
		final Object[] values = itemValues;
		for (int i = blockStart; i < end; i++) {
			if (!containsPoint(bounds, i << 2, x, y)) {
				continue;
			}
			final int result = evaluator.evaluate((T) values[i], x, y);
			if (result < best) {
				best = result;
				if (best <= lowerBound) {
					return best;
				}
			}
		}
		return best;
	}

	/**
	 * Point-in-box test against bounds laid out as
	 * {@code [minX, minY, maxX, maxY]}.
	 */
	private static boolean containsPoint(double[] b, int i, double x, double y) {
		return x >= b[i] && x <= b[i + 2] && y >= b[i + 1] && y <= b[i + 3];
	}

	private int layerSize(int layerIndex) {
		int layerStart = layerStartIndex[layerIndex];
		int layerEnd = layerStartIndex[layerIndex + 1];
		return layerEnd - layerStart;
	}

	/**
	 * Builds the internal spatial index structures from the items that have been
	 * inserted.
	 *
	 * <p>
	 * This method is idempotent and thread-safe: if multiple threads call
	 * {@code build()} concurrently the index will be prepared only once. Building
	 * performs sorting (Hilbert encoding) and allocates internal arrays; it can be
	 * relatively expensive for large datasets. If the tree contains no more than
	 * {@code nodeCapacity} items, no internal node structures are created and
	 * queries will operate by linear scan.
	 * </p>
	 */
	public void build() {
		// skip if already built
		if (!isBuilt) {
			synchronized (this) {
				if (!isBuilt) {
					// an empty or very small tree is queried by linear scan
					if (numItems > nodeCapacity) {
						sortItems();
						prepareNodeBounds();
					} else {
						itemBounds = Arrays.copyOf(itemBounds, numItems * ENV_SIZE);
						itemValues = Arrays.copyOf(itemValues, numItems);
					}
					this.isBuilt = true;
				}
			}
		}
	}

	/**
	 * Computes node bounds bottom-up from {@link #itemBounds}. Each node is the
	 * aggregate of a contiguous block of up to {@code nodeCapacity} children, so
	 * every stored node is written exactly once.
	 */
	private void prepareNodeBounds() {
		final int[] lsi = computeLayerIndices(numItems, nodeCapacity);
		final double[] nb = new double[lsi[lsi.length - 1]];
		final int blockLen = ENV_SIZE * nodeCapacity;

		// leaf layer: aggregate item bounds
		final int itemEnd = numItems * ENV_SIZE;
		for (int off = 0, leafSize = lsi[1]; off < leafSize; off += ENV_SIZE) {
			final int from = off * nodeCapacity;
			aggregateBounds(itemBounds, from, Math.min(from + blockLen, itemEnd), nb, off);
		}
		// higher layers: aggregate child node bounds
		for (int layer = 1; layer < lsi.length - 1; layer++) {
			final int layerStart = lsi[layer];
			final int childStart = lsi[layer - 1];
			final int layerSize = lsi[layer + 1] - layerStart;
			for (int off = 0; off < layerSize; off += ENV_SIZE) {
				final int from = childStart + off * nodeCapacity;
				aggregateBounds(nb, from, Math.min(from + blockLen, layerStart), nb, layerStart + off);
			}
		}

		nodeBounds = nb;
		layerStartIndex = lsi;
	}

	/**
	 * Writes the bounding box of the (non-empty) bounds {@code source[from, to)} to
	 * {@code target[offset, offset + 4)}. Bounds are laid out as
	 * {@code [minX, minY, maxX, maxY]}.
	 */
	private static void aggregateBounds(double[] source, int from, int to, double[] target, int offset) {
		double minX = source[from];
		double minY = source[from + 1];
		double maxX = source[from + 2];
		double maxY = source[from + 3];
		for (int i = from + ENV_SIZE; i < to; i += ENV_SIZE) {
			if (source[i] < minX) {
				minX = source[i];
			}
			if (source[i + 1] < minY) {
				minY = source[i + 1];
			}
			if (source[i + 2] > maxX) {
				maxX = source[i + 2];
			}
			if (source[i + 3] > maxY) {
				maxY = source[i + 3];
			}
		}
		target[offset] = minX;
		target[offset + 1] = minY;
		target[offset + 2] = maxX;
		target[offset + 3] = maxY;
	}

	private static int[] computeLayerIndices(int itemSize, int nodeCapacity) {
		IntArrayList layerIndexList = new IntArrayList();
		int layerSize = itemSize;
		int index = 0;
		do {
			layerIndexList.add(index);
			layerSize = numNodesToCover(layerSize, nodeCapacity);
			index += ENV_SIZE * layerSize;
		} while (layerSize > 1);
		return layerIndexList.toArray();
	}

	/**
	 * Computes the number of blocks (nodes) required to cover a given number of
	 * children.
	 *
	 * @param nChild
	 * @param nodeCapacity
	 * @return the number of nodes needed to cover the children
	 */
	private static int numNodesToCover(int nChild, int nodeCapacity) {
		int mult = nChild / nodeCapacity;
		int total = mult * nodeCapacity;
		if (total == nChild) {
			return mult;
		}
		return mult + 1;
	}

	/**
	 * Returns the extents (minimum bounding rectangles) of the internal index
	 * nodes.
	 *
	 * <p>
	 * The returned array contains one {@link Envelope} per internal node in the
	 * index. The ordering corresponds to the internal node ordering used by this
	 * tree (i.e. the same index offsets used by queries and nearest-neighbor
	 * traversal). Each {@link Envelope} in the returned array is a newly created
	 * object and may be freely modified by the caller.
	 * </p>
	 *
	 * @return an array of internal node envelopes, or an empty array if the index
	 *         contains no internal nodes
	 */
	public Envelope[] getBounds() {
		build();
		if (nodeBounds == null) {
			return new Envelope[0];
		}
		int numNodes = nodeBounds.length / 4;
		Envelope[] bounds = new Envelope[numNodes];
		// create from largest to smallest
		for (int i = numNodes - 1; i >= 0; i--) {
			int boundIndex = 4 * i;
			bounds[i] = new Envelope(nodeBounds[boundIndex], nodeBounds[boundIndex + 2], nodeBounds[boundIndex + 1], nodeBounds[boundIndex + 3]);
		}
		return bounds;
	}

	/**
	 * Reorders the items by the Hilbert code of their envelope centres (stable, so
	 * equal codes keep insertion order), producing exactly sized item arrays.
	 * <p>
	 * Each item is keyed by {@code (hilbertCode << 32) | insertionIndex} and the
	 * 24-bit codes are sorted with a three-pass LSD radix sort, which is linear in
	 * the number of items and touches only primitive arrays.
	 */
	private void sortItems() {
		final int n = numItems;
		final double[] src = itemBounds;
		final Object[] srcValues = itemValues;

		final int maxCell = (1 << HILBERT_LEVEL) - 1;
		final double minX = totalExtent.getMinX(), minY = totalExtent.getMinY();
		final double strideX = totalExtent.getWidth() / maxCell;
		final double strideY = totalExtent.getHeight() / maxCell;

		long[] keys = new long[n];
		for (int i = 0; i < n; i++) {
			final int o = i * ENV_SIZE;
			final double midX = (src[o + 2] - src[o]) / 2 + src[o];
			final double midY = (src[o + 3] - src[o + 1]) / 2 + src[o + 1];
			// clamp also maps NaN (zero-extent axis) to cell 0
			final int ix = Math.max(0, Math.min(maxCell, (int) ((midX - minX) / strideX)));
			final int iy = Math.max(0, Math.min(maxCell, (int) ((midY - minY) / strideY)));
			keys[i] = ((long) HilbertCode.encode(HILBERT_LEVEL, ix, iy) << 32) | i;
		}

		keys = radixSortHilbertKeys(keys);

		final double[] bounds = new double[n * ENV_SIZE];
		final Object[] values = new Object[n];
		for (int i = 0; i < n; i++) {
			final int from = (int) keys[i];
			System.arraycopy(src, from * ENV_SIZE, bounds, i * ENV_SIZE, ENV_SIZE);
			values[i] = srcValues[from];
		}
		itemBounds = bounds;
		itemValues = values;
	}

	/**
	 * Stable LSD radix sort of keys on bits 32-55 (a level-12 Hilbert code fits in
	 * 24 bits). Bytes on which all keys agree are skipped.
	 *
	 * @return the sorted keys (either the input array or a new one)
	 */
	private static long[] radixSortHilbertKeys(long[] keys) {
		final int n = keys.length;
		long[] a = keys, tmp = null;
		final int[] count = new int[256];
		for (int shift = 32; shift < 56; shift += 8) {
			Arrays.fill(count, 0);
			for (int i = 0; i < n; i++) {
				count[(int) (a[i] >>> shift) & 0xFF]++;
			}
			if (count[(int) (a[0] >>> shift) & 0xFF] == n) {
				continue; // all keys share this byte
			}
			int sum = 0;
			for (int b = 0; b < 256; b++) {
				final int c = count[b];
				count[b] = sum;
				sum += c;
			}
			if (tmp == null) {
				tmp = new long[n];
			}
			for (int i = 0; i < n; i++) {
				final long k = a[i];
				tmp[count[(int) (k >>> shift) & 0xFF]++] = k;
			}
			final long[] t = a;
			a = tmp;
			tmp = t;
		}
		return a;
	}

	/**
	 * Finds and returns the item nearest to the query point {@code q}, according to
	 * the user-supplied <em>linear</em> distance function {@code distFn}.
	 *
	 * <p>
	 * The {@link DistanceToItem} callback is used to compute the (non-squared)
	 * distance from the query coordinate to a stored item (e.g. Euclidean
	 * distance). The implementation performs a best-first traversal of the tree
	 * using bounding-box minimum-distance pruning; only items and nodes that can
	 * beat the current best distance are explored. If the index has no internal
	 * layers the search degenerates to a linear scan of all items.
	 * </p>
	 *
	 * <p>
	 * Notes and guarantees:
	 * <ul>
	 * <li>If the tree contains no items, {@code null} is returned.</li>
	 * <li>{@code distFn.distance(q, item)} must return a non-negative distance in
	 * the same units as the coordinates. Pruning relies on distance ordering being
	 * consistent with Euclidean distance to bounding rectangles.</li>
	 * <li>The returned object is the single item for which
	 * {@code distFn.distance(q, item)} is minimal (ties are broken by traversal
	 * order).</li>
	 * </ul>
	 *
	 * @param q      the query coordinate
	 * @param distFn a callback that computes the <em>linear</em> distance between
	 *               {@code q} and an item
	 * @return the nearest item according to {@code distFn}, or {@code null} if the
	 *         tree is empty
	 */
	public T nearestNeighbor(Coordinate q, DistanceToItem<T> distFn) {
		return nearestNeighborInternal(q, distFn, false);
	}

	/**
	 * Finds and returns the item nearest to the query point {@code q}, according to
	 * the user-supplied <em>squared</em> distance function {@code distSqFn}.
	 *
	 * <p>
	 * This variant expects {@code distSqFn.distance(q, item)} to return a squared
	 * distance (e.g. {@code dx*dx + dy*dy}, etc.). Using squared distances avoids
	 * the square-root typically required by Euclidean distance while preserving
	 * ordering.
	 * </p>
	 *
	 * <p>
	 * The implementation performs a best-first traversal of the tree using
	 * bounding-box minimum <em>squared</em>-distance pruning; only items and nodes
	 * that can beat the current best distance are explored. If the index has no
	 * internal layers the search degenerates to a linear scan of all items.
	 * </p>
	 *
	 * <p>
	 * Notes and guarantees:
	 * <ul>
	 * <li>If the tree contains no items, {@code null} is returned.</li>
	 * <li>{@code distSqFn.distance(q, item)} must return a non-negative scalar
	 * whose ordering is consistent with squared Euclidean distance to bounding
	 * rectangles.</li>
	 * <li>The returned object is the single item for which
	 * {@code distSqFn.distance(q, item)} is minimal (ties are broken by traversal
	 * order).</li>
	 * </ul>
	 *
	 * @param q        the query coordinate
	 * @param distSqFn a callback that computes the <em>squared</em> distance
	 *                 between {@code q} and an item
	 * @return the nearest item according to {@code distSqFn}, or {@code null} if
	 *         the tree is empty
	 */
	public T nearestNeighborSq(Coordinate q, DistanceToItem<T> distSqFn) {
		return nearestNeighborInternal(q, distSqFn, true);
	}

	/**
	 * Returns the minimum <em>squared</em> distance from {@code q} to any item,
	 * according to the user-supplied squared distance function {@code distSqFn}.
	 * <p>
	 * Performs the same best-first traversal as
	 * {@link #nearestNeighborSq(Coordinate, DistanceToItem)}, but returns the best
	 * distance found rather than the winning item. This saves callers from
	 * re-evaluating the distance to the returned item.
	 * </p>
	 *
	 * @param q        the query coordinate
	 * @param distSqFn a callback that computes the <em>squared</em> distance
	 *                 between {@code q} and an item
	 * @return the minimum squared distance, or {@link Double#NaN} if the tree is
	 *         empty
	 */
	@SuppressWarnings("unchecked")
	public double nearestDistanceSq(Coordinate q, DistanceToItem<T> distSqFn) {
		build();
		if (numItems == 0) {
			return Double.NaN;
		}

		final double qx = q.x, qy = q.y;

		final double[] itemBoundsLocal = this.itemBounds;
		final Object[] itemValuesLocal = this.itemValues;
		final double[] nodeBoundsLocal = this.nodeBounds;
		final int[] lsi = this.layerStartIndex;
		final int nodeCap = this.nodeCapacity;
		final int nItems = this.numItems;

		double bestDistSq = Double.POSITIVE_INFINITY;

		if (lsi == null) {
			for (int itemIndex = 0; itemIndex < nItems; itemIndex++) {
				final int o = itemIndex << 2;
				if (pointToRectDistanceSquared(qx, qy, itemBoundsLocal[o], itemBoundsLocal[o + 1], itemBoundsLocal[o + 2],
						itemBoundsLocal[o + 3]) >= bestDistSq) {
					continue;
				}
				final double dSq = distSqFn.distance(q, (T) itemValuesLocal[itemIndex]);
				if (dSq < bestDistSq) {
					bestDistSq = dSq;
					if (dSq == 0.0) {
						return 0.0;
					}
				}
			}
			return bestDistSq;
		}

		final Scratch sc = acquireScratch();
		try {
			final MinHeap H = sc.heap;
			H.clear();

			final int topLayer = lsi.length - 2;
			final int topStart = lsi[topLayer];
			final int topSize = lsi[topLayer + 1] - topStart;

			for (int off = 0; off < topSize; off += 4) {
				final int ni = topStart + off;
				final double mdSq = pointToRectDistanceSquared(qx, qy, nodeBoundsLocal[ni], nodeBoundsLocal[ni + 1], nodeBoundsLocal[ni + 2],
						nodeBoundsLocal[ni + 3]);
				if (mdSq < bestDistSq) {
					H.push(mdSq, topLayer, off);
				}
			}

			while (!H.isEmpty()) {
				if (H.peekKey() >= bestDistSq) {
					break;
				}

				final int layer = H.peekLayer();
				final int off = H.peekOff();
				H.pop();

				if (layer == 0) {
					final int blockStart = (off >>> 2) * nodeCap;
					final int blockEnd = Math.min(blockStart + nodeCap, nItems);
					for (int itemIndex = blockStart; itemIndex < blockEnd; itemIndex++) {
						final int o = itemIndex << 2;
						if (pointToRectDistanceSquared(qx, qy, itemBoundsLocal[o], itemBoundsLocal[o + 1], itemBoundsLocal[o + 2],
								itemBoundsLocal[o + 3]) >= bestDistSq) {
							continue;
						}
						final double dSq = distSqFn.distance(q, (T) itemValuesLocal[itemIndex]);
						if (dSq < bestDistSq) {
							bestDistSq = dSq;
							if (dSq == 0.0) {
								return 0.0;
							}
						}
					}
				} else {
					final int childLayer = layer - 1;
					final int childStart = lsi[childLayer];
					final int childSize = lsi[childLayer + 1] - childStart;
					final int blockStart = off * nodeCap;
					final int blockEnd = Math.min(childSize, blockStart + (nodeCap << 2));
					for (int childOff = blockStart; childOff < blockEnd; childOff += 4) {
						final int ni = childStart + childOff;
						final double mdSq = pointToRectDistanceSquared(qx, qy, nodeBoundsLocal[ni], nodeBoundsLocal[ni + 1], nodeBoundsLocal[ni + 2],
								nodeBoundsLocal[ni + 3]);
						if (mdSq < bestDistSq) {
							H.push(mdSq, childLayer, childOff);
						}
					}
				}
			}

			return bestDistSq;
		} finally {
			releaseScratch(sc);
		}
	}

	@SuppressWarnings("unchecked")
	private T nearestNeighborInternal(Coordinate q, DistanceToItem<T> distFn, boolean squared) {
		build();
		if (numItems == 0) {
			return null;
		}

		final double qx = q.x, qy = q.y;

		final double[] itemBoundsLocal = this.itemBounds;
		final Object[] itemValuesLocal = this.itemValues;
		final double[] nodeBoundsLocal = this.nodeBounds;
		final int[] lsi = this.layerStartIndex;
		final int nodeCap = this.nodeCapacity;
		final int nItems = this.numItems;

		T best = null;
		double bestDistSq = Double.POSITIVE_INFINITY;

		// Small tree: linear scan with per-item envelope pruning
		if (lsi == null) {
			for (int itemIndex = 0; itemIndex < nItems; itemIndex++) {
				final int o = itemIndex << 2;
				final double mdSq = pointToRectDistanceSquared(qx, qy, itemBoundsLocal[o], itemBoundsLocal[o + 1], itemBoundsLocal[o + 2],
						itemBoundsLocal[o + 3]);
				if (mdSq >= bestDistSq) {
					continue;
				}

				final T value = (T) itemValuesLocal[itemIndex];
				final double d = distFn.distance(q, value);
				final double dSq = squared ? d : d * d;
				if (dSq < bestDistSq) {
					bestDistSq = dSq;
					best = value;
					if (dSq == 0.0) {
						return best;
					}
				}
			}
			return best;
		}

		final Scratch sc = acquireScratch();
		try {
			final MinHeap H = sc.heap;
			H.clear();

			final int topLayer = lsi.length - 2;
			final int topStart = lsi[topLayer];
			final int topSize = lsi[topLayer + 1] - topStart;

			// seed heap with top-layer nodes
			for (int off = 0; off < topSize; off += 4) {
				final int ni = topStart + off;
				final double mdSq = pointToRectDistanceSquared(qx, qy, nodeBoundsLocal[ni], nodeBoundsLocal[ni + 1], nodeBoundsLocal[ni + 2],
						nodeBoundsLocal[ni + 3]);
				if (mdSq < bestDistSq) {
					H.push(mdSq, topLayer, off);
				}
			}

			while (!H.isEmpty()) {
				if (H.peekKey() >= bestDistSq) {
					break;
				}

				final int layer = H.peekLayer();
				final int off = H.peekOff();
				H.pop();

				if (layer == 0) {
					// Leaf-adjacent: scan items in this node
					final int blockStart = (off >>> 2) * nodeCap;
					final int blockEnd = Math.min(blockStart + nodeCap, nItems);
					for (int itemIndex = blockStart; itemIndex < blockEnd; itemIndex++) {
						final int o = itemIndex << 2;
						final double itemMdSq = pointToRectDistanceSquared(qx, qy, itemBoundsLocal[o], itemBoundsLocal[o + 1], itemBoundsLocal[o + 2],
								itemBoundsLocal[o + 3]);
						if (itemMdSq >= bestDistSq) {
							continue;
						}

						final T value = (T) itemValuesLocal[itemIndex];
						final double d = distFn.distance(q, value);
						final double dSq = squared ? d : d * d;
						if (dSq < bestDistSq) {
							bestDistSq = dSq;
							best = value;
							if (dSq == 0.0) {
								return best;
							}
						}
					}
				} else {
					// Intermediate: push children that can beat current best
					final int childLayer = layer - 1;
					final int childStart = lsi[childLayer];
					final int childSize = lsi[childLayer + 1] - childStart;
					final int blockStart = off * nodeCap;
					final int blockEnd = Math.min(childSize, blockStart + (nodeCap << 2));
					for (int childOff = blockStart; childOff < blockEnd; childOff += 4) {
						final int ni = childStart + childOff;
						final double mdSq = pointToRectDistanceSquared(qx, qy, nodeBoundsLocal[ni], nodeBoundsLocal[ni + 1], nodeBoundsLocal[ni + 2],
								nodeBoundsLocal[ni + 3]);
						if (mdSq < bestDistSq) {
							H.push(mdSq, childLayer, childOff);
						}
					}
				}
			}

			return best;
		} finally {
			releaseScratch(sc);
		}
	}

	private double mindistToItemSquared(double qx, double qy, int itemIndex) {
		int o = itemIndex * ENV_SIZE;
		double minX = itemBounds[o];
		double minY = itemBounds[o + 1];
		double maxX = itemBounds[o + 2];
		double maxY = itemBounds[o + 3];
		return pointToRectDistanceSquared(qx, qy, minX, minY, maxX, maxY);
	}

	/**
	 * Finds and returns all items whose <em>linear</em> distance to the query point
	 * {@code q} is less than or equal to {@code maxDistance}, according to the
	 * user-supplied distance function {@code distFn}.
	 *
	 * <p>
	 * The {@link DistanceToItem} callback is used to compute the (non-squared)
	 * distance from the query coordinate to a stored item. The implementation
	 * performs a depth-first traversal of the tree using bounding-box
	 * minimum-distance pruning: only items and nodes whose minimum possible
	 * distance to {@code q} is ≤ {@code maxDistance} are explored. If the index has
	 * no internal layers the search degenerates to a linear scan of all items.
	 * </p>
	 *
	 * <p>
	 * Notes and guarantees:
	 * <ul>
	 * <li>If the tree contains no items, an empty list is returned.</li>
	 * <li>If {@code maxDistance} is negative or NaN, an empty list is
	 * returned.</li>
	 * <li>{@code distFn.distance(q, item)} must return a non-negative distance in
	 * the same units as the coordinates. Pruning assumes ordering consistent with
	 * Euclidean distance to bounding rectangles.</li>
	 * <li>All items for which {@code distFn.distance(q, item) <= maxDistance} will
	 * be returned (no false negatives); items with distance &gt;
	 * {@code maxDistance} will not be returned (no false positives).</li>
	 * <li>The returned list is not sorted by distance; iteration order follows the
	 * traversal order used by the algorithm.</li>
	 * </ul>
	 *
	 * @param q           the query coordinate
	 * @param maxDistance the inclusive <em>linear</em> distance threshold; must be
	 *                    non-negative to return any items
	 * @param distFn      a callback that computes the <em>linear</em> distance
	 *                    between {@code q} and an item
	 * @return a list of items whose distance to {@code q} is less than or equal to
	 *         {@code maxDistance}; an empty list if none match, the tree is empty,
	 *         or {@code maxDistance} is negative/NaN
	 * @see DistanceToItem
	 */
	public List<T> rangeQuery(Coordinate q, double maxDistance, DistanceToItem<T> distFn) {
		return rangeQueryInternal(q, maxDistance, distFn, false);
	}

	/**
	 * Finds and returns all items whose <em>squared</em> distance to the query
	 * point {@code q} is less than or equal to {@code maxDistanceSq}, according to
	 * the user-supplied squared-distance function {@code distSqFn}.
	 *
	 * <p>
	 * This variant expects {@code distSqFn.distance(q, item)} to return a squared
	 * distance (e.g. {@code dx*dx + dy*dy}). Using squared distances avoids the
	 * square-root typically required by Euclidean distance while preserving
	 * ordering.
	 * </p>
	 *
	 * <p>
	 * The implementation performs a depth-first traversal of the tree using
	 * bounding-box minimum <em>squared</em>-distance pruning: only items and nodes
	 * whose minimum possible squared distance to {@code q} is ≤
	 * {@code maxDistanceSq} are explored. If the index has no internal layers the
	 * search degenerates to a linear scan of all items.
	 * </p>
	 *
	 * <p>
	 * Notes and guarantees:
	 * <ul>
	 * <li>If the tree contains no items, an empty list is returned.</li>
	 * <li>If {@code maxDistanceSq} is negative or NaN, an empty list is
	 * returned.</li>
	 * <li>{@code distSqFn.distance(q, item)} must return a non-negative scalar
	 * whose ordering is consistent with squared Euclidean distance to bounding
	 * rectangles.</li>
	 * <li>All items for which {@code distSqFn.distance(q, item) <= maxDistanceSq}
	 * will be returned (no false negatives); items with distance &gt;
	 * {@code maxDistanceSq} will not be returned (no false positives).</li>
	 * <li>The returned list is not sorted by distance; iteration order follows the
	 * traversal order used by the algorithm.</li>
	 * </ul>
	 *
	 * @param q             the query coordinate
	 * @param maxDistanceSq the inclusive <em>squared</em> distance threshold; must
	 *                      be non-negative to return any items
	 * @param distSqFn      a callback that computes the <em>squared</em> distance
	 *                      between {@code q} and an item
	 * @return a list of items whose squared distance to {@code q} is less than or
	 *         equal to {@code maxDistanceSq}; an empty list if none match, the tree
	 *         is empty, or {@code maxDistanceSq} is negative/NaN
	 * @see DistanceToItem
	 */
	public List<T> rangeQuerySq(Coordinate q, double maxDistanceSq, DistanceToItem<T> distSqFn) {
		// distSqFn returns SQUARED distance; maxDistanceSq is SQUARED
		return rangeQueryInternal(q, maxDistanceSq, distSqFn, true);
	}

	@SuppressWarnings("unchecked")
	private List<T> rangeQueryInternal(Coordinate q, double maxDistance, DistanceToItem<T> distFn, boolean isSquared) {
		build();
		List<T> result = new ArrayList<>();
		if (numItems == 0 || !(maxDistance >= 0.0)) {
			return result; // empty or negative/NaN distance
		}

		final double qx = q.x, qy = q.y;

		// IMPORTANT: interpret threshold according to isSquared
		final double thresholdSq = isSquared ? maxDistance : maxDistance * maxDistance;

		// Degenerate case: no internal layers; scan items linearly
		if (layerStartIndex == null) {
			for (int itemIndex = 0; itemIndex < numItems; itemIndex++) {
				// cheap prune by item envelope
				double itemMdSq = mindistToItemSquared(qx, qy, itemIndex);
				if (itemMdSq > thresholdSq) {
					continue;
				}

				T value = (T) itemValues[itemIndex];
				double d = distFn.distance(q, value);
				double dSq = isSquared ? d : d * d;
				if (dSq <= thresholdSq) {
					result.add(value);
				}
			}
			return result;
		}

		// Depth-first traversal over a reused primitive stack. With fanout B and L
		// stored layers, a DFS stack never holds more than 1 + L(B - 1) entries.
		final Scratch sc = acquireScratch();
		try {
			sc.ensureStackCap(1 + (layerStartIndex.length - 1) * (nodeCapacity - 1));
			final int[] stackLayer = sc.stackLayer;
			final int[] stackOff = sc.stackOff;
			int sp = 0;

			// Seed with top-layer nodes whose MBR min-dist <= threshold
			final int topLayer = layerStartIndex.length - 2;
			final int topLayerSize = layerSize(topLayer);
			for (int off = 0; off < topLayerSize; off += ENV_SIZE) {
				if (mindistToNodeSquared(qx, qy, topLayer, off) <= thresholdSq) {
					stackLayer[sp] = topLayer;
					stackOff[sp] = off;
					sp++;
				}
			}

			while (sp > 0) {
				sp--;
				final int layer = stackLayer[sp];
				final int off = stackOff[sp];

				if (layer == 0) {
					// Leaf-adjacent: test items in this node
					final int blockStart = (off >>> 2) * nodeCapacity;
					final int blockEnd = Math.min(blockStart + nodeCapacity, numItems);
					for (int itemIndex = blockStart; itemIndex < blockEnd; itemIndex++) {
						// cheap prune by item envelope
						if (mindistToItemSquared(qx, qy, itemIndex) > thresholdSq) {
							continue;
						}
						final T value = (T) itemValues[itemIndex];
						final double d = distFn.distance(q, value);
						final double dSq = isSquared ? d : d * d;
						if (dSq <= thresholdSq) {
							result.add(value);
						}
					}
				} else {
					// Intermediate: push children whose MBR min-dist <= threshold
					final int childLayer = layer - 1;
					final int childLayerSize = layerSize(childLayer);
					final int blockStart = off * nodeCapacity;
					final int blockEnd = Math.min(childLayerSize, blockStart + ENV_SIZE * nodeCapacity);
					for (int childOff = blockStart; childOff < blockEnd; childOff += ENV_SIZE) {
						if (mindistToNodeSquared(qx, qy, childLayer, childOff) <= thresholdSq) {
							stackLayer[sp] = childLayer;
							stackOff[sp] = childOff;
							sp++;
						}
					}
				}
			}

			return result;
		} finally {
			releaseScratch(sc);
		}
	}

	/**
	 * Returns this thread's scratch space, or a fresh instance if it is already in
	 * use by an enclosing query on this thread (a reentrant call from a callback).
	 */
	private Scratch acquireScratch() {
		Scratch sc = tlsScratch.get();
		if (sc.inUse) {
			sc = new Scratch(64, 64);
		}
		sc.inUse = true;
		return sc;
	}

	private static void releaseScratch(Scratch sc) {
		sc.inUse = false;
	}

	private double mindistToNodeSquared(double qx, double qy, int layerIndex, int nodeOffset) {
		int nodeIndex = layerStartIndex[layerIndex] + nodeOffset;
		double minX = nodeBounds[nodeIndex];
		double minY = nodeBounds[nodeIndex + 1];
		double maxX = nodeBounds[nodeIndex + 2];
		double maxY = nodeBounds[nodeIndex + 3];
		return pointToRectDistanceSquared(qx, qy, minX, minY, maxX, maxY);
	}

	private static double pointToRectDistanceSquared(double qx, double qy, double minX, double minY, double maxX, double maxY) {
		double dx = 0.0;
		if (qx < minX) {
			dx = minX - qx;
		} else if (qx > maxX) {
			dx = qx - maxX;
		}

		double dy = 0.0;
		if (qy < minY) {
			dy = minY - qy;
		} else if (qy > maxY) {
			dy = qy - maxY;
		}

		return dx * dx + dy * dy;
	}

	/**
	 * Functional interface used to compute the distance between a query coordinate
	 * and an item stored in the tree.
	 *
	 * <p>
	 * <b>Example</b> (lambda):
	 * </p>
	 * 
	 * <pre>
	 * var dist = (q, item) -> q.distance(item.coord());
	 * </pre>
	 *
	 * @param <T> item type stored in the tree
	 */
	@FunctionalInterface
	public interface DistanceToItem<T> {
		/**
		 * Computes the scalar distance from the query point {@code q} to the supplied
		 * {@code item}.
		 *
		 * <p>
		 * Implementations should return a non-negative value. The tre e uses these
		 * distances for ranking candidates during nearest-neighbor search; for best
		 * performance the function should be inexpensive to compute.
		 * </p>
		 *
		 * @param q    the query coordinate
		 * @param item the item whose distance to {@code q} should be computed
		 * @return the distance from {@code q} to {@code item} (must be &gt;= 0)
		 */
		double distance(Coordinate q, T item);
	}

	/**
	 * Computes an integer result for an item whose envelope contains a query point.
	 * Used by {@link #queryPointMin(double, double, PointEvaluator, int, int)}.
	 *
	 * @param <T> the type of items evaluated
	 */
	@FunctionalInterface
	public interface PointEvaluator<T> {
		/**
		 * @param item the item whose envelope contains the point
		 * @param x    the point x-coordinate
		 * @param y    the point y-coordinate
		 * @return the result for this item
		 */
		int evaluate(T item, double x, double y);
	}

	/**
	 * Visitor interface used by {@link #query(Envelope, ItemVisitor)} to process
	 * items that intersect a query envelope.
	 *
	 * @param <T> the type of items visited
	 */
	public interface ItemVisitor<T> {
		/**
		 * Invoked for each item whose envelope intersects the current query envelope.
		 *
		 * @param item the item being visited
		 * @return {@code true} to continue visiting additional items, {@code false} to
		 *         terminate the traversal early
		 */
		boolean visitItem(T item);
	}

	private static final class Scratch {
		final MinHeap heap;
		boolean inUse;
		int[] stackLayer;
		int[] stackOff;

		Scratch(int heapCap, int stackCap) {
			this.heap = new MinHeap(heapCap);
			this.stackLayer = new int[stackCap];
			this.stackOff = new int[stackCap];
		}

		void ensureStackCap(int need) {
			if (need <= stackLayer.length) {
				return;
			}
			int n = Integer.highestOneBit(need - 1) << 1;
			stackLayer = Arrays.copyOf(stackLayer, n);
			stackOff = Arrays.copyOf(stackOff, n);
		}
	}

	private static final class MinHeap {
		double[] key; // minDistSq
		int[] layer;
		int[] off;
		int size;

		MinHeap(int cap) {
			key = new double[Math.max(8, cap)];
			layer = new int[key.length];
			off = new int[key.length];
		}

		boolean isEmpty() {
			return size == 0;
		}

		void clear() {
			size = 0;
		}

		void push(double k, int l, int o) {
			int i = size;
			if (i == key.length) {
				grow();
			}
			size = i + 1;
			// hole technique: shift parents down, write the new entry once
			while (i > 0) {
				final int p = (i - 1) >>> 1;
				if (key[p] <= k) {
					break;
				}
				key[i] = key[p];
				layer[i] = layer[p];
				off[i] = off[p];
				i = p;
			}
			key[i] = k;
			layer[i] = l;
			off[i] = o;
		}

		void grow() {
			int n = key.length << 1;
			key = Arrays.copyOf(key, n);
			layer = Arrays.copyOf(layer, n);
			off = Arrays.copyOf(off, n);
		}

		double peekKey() {
			return key[0];
		}

		int peekLayer() {
			return layer[0];
		}

		int peekOff() {
			return off[0];
		}

		void pop() {
			final int n = --size;
			if (n == 0) {
				return;
			}
			final double k = key[n];
			final int l = layer[n];
			final int o = off[n];
			final int half = n >>> 1;
			int i = 0;
			// hole technique: shift smaller children up, write the moved entry once
			while (i < half) {
				int child = (i << 1) + 1;
				final int right = child + 1;
				if (right < n && key[right] < key[child]) {
					child = right;
				}
				if (k <= key[child]) {
					break;
				}
				key[i] = key[child];
				layer[i] = layer[child];
				off[i] = off[child];
				i = child;
			}
			key[i] = k;
			layer[i] = l;
			off[i] = o;
		}
	}
}