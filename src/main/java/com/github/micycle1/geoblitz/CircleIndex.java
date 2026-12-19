package com.github.micycle1.geoblitz;

import java.util.Objects;

/**
 * An incremental spatial index for circles supporting fast nearest-circle
 * (minimum clearance), k-nearest, containment and range queries.
 * <p>
 * Uses a height-balanced binary bounding volume hierarchy (BVH) whose leaves
 * store circles in packed primitive arrays. Each node bounds the <em>centres</em> of its circles with an
 * axis-aligned box and records the min/max radius, giving the clearance lower
 * bound {@code dist(q, box) - maxR} for an entire subtree.
 * <p>
 * Insertion descends by minimum bound enlargement and rebalances with AVL-style
 * rotations, so tree depth is {@code O(log n)} even for duplicate circles.
 * <p>
 * Coordinates and radii must be finite; radii must be non-negative. Queries
 * allocate no traversal scratch, so concurrent queries are safe provided the
 * tree is safely published and not being modified.
 *
 * @param <T> stored value type
 * @author Michael Carleton
 */
public final class CircleIndex<T> {

	/** Default leaf capacity. */
	public static final int DEFAULT_LEAF_SIZE = 32;

	private static final double INF = Double.POSITIVE_INFINITY;

	private final int leafSize;
	private Node<T> root;
	private int size;

	/**
	 * Creates an empty tree with the {@linkplain #DEFAULT_LEAF_SIZE default} leaf
	 * capacity.
	 */
	public CircleIndex() {
		this(DEFAULT_LEAF_SIZE);
	}

	/**
	 * Creates an empty tree with the given leaf capacity. Smaller leaves favour
	 * selective queries; larger leaves favour insertion and broad range queries.
	 *
	 * @param leafSize maximum circles per leaf (&gt;= 2)
	 */
	public CircleIndex(int leafSize) {
		if (leafSize < 2) {
			throw new IllegalArgumentException("leafSize must be >= 2");
		}
		this.leafSize = leafSize;
	}

	/**
	 * @return the number of indexed circles
	 */
	public int size() {
		return size;
	}

	/**
	 * @return the largest radius inserted so far (0 if empty)
	 */
	public double maxRadius() {
		return root == null ? 0.0 : root.maxR;
	}

	// ------------------------------------------------------------------
	// Insertion
	// ------------------------------------------------------------------

	/**
	 * Inserts a circle and its associated value.
	 *
	 * @param x     centre x
	 * @param y     centre y
	 * @param r     radius (non-negative)
	 * @param value associated value
	 */
	public void insert(double x, double y, double r, T value) {
		if (root == null) {
			root = new Node<>(leafSize);
			root.append(x, y, r, value);
		} else {
			root = insert(root, x, y, r, value, leafSize);
		}
		size++;
	}

	private static <T> Node<T> insert(Node<T> n, double x, double y, double r, T value, int leafSize) {
		if (n.left == null) {
			n.append(x, y, r, value);
			return n.count > leafSize ? n.split(leafSize) : n;
		}

		Node<T> a = n.left;
		Node<T> b = n.right;
		double costA = a.enlargement(x, y, r);
		double costB = b.enlargement(x, y, r);

		// bounds only grow during insertion
		n.expand(x, y, r);

		if (costA < costB || (costA == costB && a.height <= b.height)) {
			int oldHeight = a.height;
			n.left = insert(a, x, y, r, value, leafSize);
			if (n.left.height == oldHeight) {
				return n;
			}
		} else {
			int oldHeight = b.height;
			n.right = insert(b, x, y, r, value, leafSize);
			if (n.right.height == oldHeight) {
				return n;
			}
		}
		return balance(n);
	}

	/**
	 * Height-balancing rotation. Children are unordered, so the rotation may also
	 * pick the grandchild pairing with the tighter union.
	 */
	private static <T> Node<T> balance(Node<T> n) {
		Node<T> a = n.left;
		Node<T> b = n.right;
		int delta = a.height - b.height;

		if (delta >= -1 && delta <= 1) {
			n.height = 1 + Math.max(a.height, b.height);
			return n;
		}

		Node<T> tall = delta > 0 ? a : b;
		Node<T> small = delta > 0 ? b : a;
		Node<T> u = tall.left;
		Node<T> v = tall.right;

		// move the shorter grandchild (u) beneath the demoted node
		if (u.height > v.height || (u.height == v.height && unionCost(small, u) > unionCost(small, v))) {
			Node<T> tmp = u;
			u = v;
			v = tmp;
		}

		n.join(small, u);
		tall.join(n, v);
		return tall;
	}

	private static double unionCost(Node<?> a, Node<?> b) {
		return (Math.max(a.maxX, b.maxX) - Math.min(a.minX, b.minX)) + (Math.max(a.maxY, b.maxY) - Math.min(a.minY, b.minY))
				+ (Math.max(a.maxR, b.maxR) - Math.min(a.minR, b.minR));
	}

	// ------------------------------------------------------------------
	// Geometric primitives
	// ------------------------------------------------------------------

	/** Distance from q to the closed interval [min, max]. */
	private static double gap(double q, double min, double max) {
		return Math.max(0.0, Math.max(min - q, q - max));
	}

	/** Euclidean length with hypot fallback for extreme magnitudes. */
	private static double length(double dx, double dy) {
		double d2 = dx * dx + dy * dy;
		if (d2 >= Double.MIN_NORMAL && d2 < INF) {
			return Math.sqrt(d2);
		}
		if (dx == 0.0 && dy == 0.0) {
			return 0.0;
		}
		return Math.hypot(dx, dy);
	}

	/** Inclusive test hypot(dx, dy) &lt;= radius, sqrt-free in the normal range. */
	private static boolean within(double dx, double dy, double radius) {
		if (radius < 0.0) {
			return false;
		}
		if (radius == 0.0) {
			return dx == 0.0 && dy == 0.0;
		}
		double r2 = radius * radius;
		if (r2 >= Double.MIN_NORMAL && r2 < INF) {
			return dx * dx + dy * dy <= r2;
		}
		return Math.hypot(dx, dy) <= radius;
	}

	/** Lower bound on the clearance of every circle in the subtree. */
	private static double lowerBound(Node<?> n, double qx, double qy) {
		return length(gap(qx, n.minX, n.maxX), gap(qy, n.minY, n.maxY)) - n.maxR;
	}

	// ------------------------------------------------------------------
	// Existence and range queries
	// ------------------------------------------------------------------

	/**
	 * Tests whether the query point lies inside (or on) any indexed circle.
	 *
	 * @param qx query x
	 * @param qy query y
	 * @return true if some circle contains the point
	 */
	public boolean existsInside(double qx, double qy) {
		return root != null && range(root, qx, qy, 0.0, 0.0, null);
	}

	/**
	 * Returns whether any circle satisfies {@code hypot(q - c) + (R - r) <= limitMetric},
	 * i.e. has clearance at most {@code limitMetric - R}. With {@code R = maxRadius()},
	 * {@code limitMetric = R} tests containment.
	 *
	 * @param qx          query x
	 * @param qy          query y
	 * @param R           embedding radius, typically {@link #maxRadius()}
	 * @param limitMetric inclusive metric threshold
	 * @return true if any circle satisfies the threshold
	 */
	public boolean existsWithinMetric(double qx, double qy, double R, double limitMetric) {
		return root != null && rangeMetric(qx, qy, R, limitMetric, null);
	}

	/**
	 * Callback for {@link #query}.
	 *
	 * @param <T> stored value type
	 */
	@FunctionalInterface
	public interface CircleVisitor<T> {
		/**
		 * @return {@code false} to stop traversal early
		 */
		boolean visit(double x, double y, double r, T value);
	}

	/**
	 * Visits every circle satisfying the metric threshold (see
	 * {@link #existsWithinMetric}), in unspecified order. The visitor must not
	 * modify this tree.
	 */
	public void query(double qx, double qy, double R, double limitMetric, CircleVisitor<T> visitor) {
		Objects.requireNonNull(visitor);
		if (root != null) {
			rangeMetric(qx, qy, R, limitMetric, visitor);
		}
	}

	private boolean rangeMetric(double qx, double qy, double R, double limit, CircleVisitor<T> visitor) {
		// When limit and R are close, fold R into limit to avoid cancellation
		// (limit == R becomes an exact containment test).
		if (limit >= R * 0.5 && limit * 0.5 <= R) {
			limit -= R;
			R = 0.0;
		}
		return range(root, qx, qy, R, limit, visitor);
	}

	/**
	 * Returns true when traversal should terminate. A null visitor means an
	 * existence query.
	 */
	private static <T> boolean range(Node<T> n, double qx, double qy, double R, double limit, CircleVisitor<T> visitor) {
		double reach = limit + (n.maxR - R);
		if (reach < 0.0) {
			return false;
		}
		if (!within(gap(qx, n.minX, n.maxX), gap(qy, n.minY, n.maxY), reach)) {
			return false;
		}

		if (n.left != null) {
			return range(n.left, qx, qy, R, limit, visitor) || range(n.right, qx, qy, R, limit, visitor);
		}

		final double[] data = n.data;
		final int end = n.count * 3;
		for (int p = 0; p < end; p += 3) {
			double r = data[p + 2];
			double t = limit + (r - R);
			if (t < 0.0) {
				continue;
			}
			double x = data[p];
			double y = data[p + 1];
			if (within(qx - x, qy - y, t)) {
				if (visitor == null || !visitor.visit(x, y, r, n.value(p / 3))) {
					return true;
				}
			}
		}
		return false;
	}

	// ------------------------------------------------------------------
	// Nearest / k-nearest
	// ------------------------------------------------------------------

	/**
	 * Finds the circle with minimum signed clearance {@code hypot(q - c) - r}.
	 *
	 * @return the result, or null if empty
	 */
	public Nearest<T> nearest(double qx, double qy) {
		if (root == null) {
			return null;
		}
		Nearest<T> result = new Nearest<>();
		search(root, qx, qy, INF, result, null);
		return result;
	}

	/**
	 * Allocation-free variant of {@link #nearest(double, double)}: writes into
	 * {@code out}.
	 *
	 * @return {@code out}, or null if empty
	 */
	public Nearest<T> nearest(double qx, double qy, Nearest<T> out) {
		if (root == null) {
			return null;
		}
		Objects.requireNonNull(out);
		search(root, qx, qy, INF, out, null);
		return out;
	}

	/**
	 * Returns up to {@code k} circles sorted by increasing clearance.
	 */
	@SuppressWarnings("unchecked")
	public Nearest<T>[] kNearest(double qx, double qy, int k) {
		k = Math.min(k, size);
		if (k <= 0) {
			return (Nearest<T>[]) new Nearest<?>[0];
		}
		Nearest<T>[] out = (Nearest<T>[]) new Nearest<?>[k];
		if (k == 1) {
			out[0] = nearest(qx, qy);
			return out;
		}
		Heap<T> heap = new Heap<>(out);
		search(root, qx, qy, INF, null, heap);
		heap.sort();
		return out;
	}

	/**
	 * Near-first branch-and-bound. Returns the updated cutoff (best clearance for
	 * nearest; worst retained clearance once the kNN heap is full).
	 */
	private double search(Node<T> n, double qx, double qy, double cutoff, Nearest<T> single, Heap<T> heap) {
		if (n.left == null) {
			return heap == null ? nearestLeaf(n, qx, qy, cutoff, single) : nearestLeafK(n, qx, qy, cutoff, heap);
		}

		Node<T> a = n.left;
		Node<T> b = n.right;
		double da = lowerBound(a, qx, qy);
		double db = lowerBound(b, qx, qy);
		if (db < da) {
			Node<T> tmp = a;
			a = b;
			b = tmp;
			double d = da;
			da = db;
			db = d;
		}

		if (da < cutoff || cutoff == INF) {
			cutoff = search(a, qx, qy, cutoff, single, heap);
			// test the far child against the improved cutoff
			if (db < cutoff || cutoff == INF) {
				cutoff = search(b, qx, qy, cutoff, single, heap);
			}
		}
		return cutoff;
	}

	/**
	 * Returns the minimum signed clearance {@code hypot(q - c) - r} over all
	 * circles, i.e. the largest radius a circle centred at the query point could
	 * have without overlapping any indexed circle (negative if the point lies
	 * inside one). Cheaper than {@link #nearest(double, double)} when the identity
	 * of the nearest circle is not needed.
	 *
	 * @param qx query x
	 * @param qy query y
	 * @return the minimum clearance, or {@code +Infinity} if empty
	 */
	public double clearance(double qx, double qy) {
		return root == null ? INF : clearance(root, qx, qy, INF);
	}

	private static double clearance(Node<?> n, double qx, double qy, double best) {
		while (n.left != null) {
			Node<?> a = n.left;
			Node<?> b = n.right;
			double da = lowerBound(a, qx, qy);
			double db = lowerBound(b, qx, qy);
			if (db < da) {
				Node<?> tmp = a;
				a = b;
				b = tmp;
				double d = da;
				da = db;
				db = d;
			}
			if (da >= best) {
				return best;
			}
			if (db >= best) {
				n = a;
				continue;
			}
			best = clearance(a, qx, qy, best);
			if (db >= best) {
				return best;
			}
			n = b;
		}

		final double[] d = n.data;
		final int end = n.count * 3;
		for (int p = 0; p < end; p += 3) {
			double r = d[p + 2];
			if (-r >= best) {
				continue;
			}
			double c = length(qx - d[p], qy - d[p + 1]) - r;
			if (c < best) {
				best = c;
			}
		}
		return best;
	}

	private double nearestLeaf(Node<T> n, double qx, double qy, double cutoff, Nearest<T> out) {
		final double[] data = n.data;
		final int end = n.count * 3;
		int winner = -1;
		double winnerDistance = 0.0;

		for (int p = 0; p < end; p += 3) {
			double r = data[p + 2];
			if (-r >= cutoff) {
				continue; // even the centre cannot beat the cutoff
			}
			double d = length(qx - data[p], qy - data[p + 1]);
			double clearance = d - r;
			if (clearance < cutoff || cutoff == INF) {
				cutoff = clearance;
				winner = p;
				winnerDistance = d;
			}
		}
		if (winner >= 0) {
			out.set(n, winner, winnerDistance, root.maxR);
		}
		return cutoff;
	}

	private double nearestLeafK(Node<T> n, double qx, double qy, double cutoff, Heap<T> heap) {
		final double[] data = n.data;
		final int end = n.count * 3;
		for (int p = 0; p < end; p += 3) {
			double r = data[p + 2];
			if (-r >= cutoff) {
				continue;
			}
			double d = length(qx - data[p], qy - data[p + 1]);
			double clearance = d - r;
			if (clearance < cutoff || cutoff == INF) {
				cutoff = heap.offer(n, p, d, root.maxR);
			}
		}
		return cutoff;
	}

	/** Bounded max-heap that uses the output array as storage. */
	private static final class Heap<T> {
		final Nearest<T>[] items;
		int size;

		Heap(Nearest<T>[] items) {
			this.items = items;
		}

		double offer(Node<T> n, int p, double distance, double R) {
			final Nearest<T>[] a = items;
			if (size < a.length) {
				Nearest<T> item = new Nearest<>();
				item.set(n, p, distance, R);
				a[size++] = item;
				if (size < a.length) {
					return INF;
				}
				for (int i = (size >>> 1) - 1; i >= 0; i--) { // Floyd heapify
					siftDown(i, size);
				}
			} else {
				a[0].set(n, p, distance, R); // reuse evicted result
				siftDown(0, size);
			}
			return a[0].clearance;
		}

		private void siftDown(int i, int end) {
			final Nearest<T>[] a = items;
			Nearest<T> item = a[i];
			double key = item.clearance;
			int half = end >>> 1;
			while (i < half) {
				int child = (i << 1) + 1;
				int right = child + 1;
				if (right < end && a[right].clearance > a[child].clearance) {
					child = right;
				}
				Nearest<T> c = a[child];
				if (c.clearance <= key) {
					break;
				}
				a[i] = c;
				i = child;
			}
			a[i] = item;
		}

		/** In-place heap sort into ascending clearance. */
		void sort() {
			final Nearest<T>[] a = items;
			for (int end = size - 1; end > 0; end--) {
				Nearest<T> max = a[0];
				a[0] = a[end];
				a[end] = max;
				siftDown(0, end);
			}
		}
	}

	// ------------------------------------------------------------------
	// BVH node
	// ------------------------------------------------------------------

	private static final class Node<T> {
		// bounding box of centres (not circumferences), plus radius range
		double minX, minY, maxX, maxY;
		double minR, maxR;

		Node<T> left, right;
		int height;

		// leaves only: interleaved [x0, y0, r0, x1, ...]; +1 slot for overflow
		double[] data;
		Object[] values;
		int count;

		/** Empty leaf. */
		Node(int leafSize) {
			data = new double[(leafSize + 1) * 3];
			values = new Object[leafSize + 1];
		}

		/** Internal node. */
		Node(Node<T> a, Node<T> b) {
			join(a, b);
		}

		@SuppressWarnings("unchecked")
		T value(int i) {
			return (T) values[i];
		}

		void append(double x, double y, double r, T value) {
			int i = count++;
			int p = i * 3;
			data[p] = x;
			data[p + 1] = y;
			data[p + 2] = r;
			values[i] = value;
			if (i == 0) {
				minX = maxX = x;
				minY = maxY = y;
				minR = maxR = r;
			} else {
				expand(x, y, r);
			}
		}

		void expand(double x, double y, double r) {
			if (x < minX) {
				minX = x;
			}
			if (x > maxX) {
				maxX = x;
			}
			if (y < minY) {
				minY = y;
			}
			if (y > maxY) {
				maxY = y;
			}
			if (r < minR) {
				minR = r;
			}
			if (r > maxR) {
				maxR = r;
			}
		}

		/** Increase in the sum of the x/y/r extents if (x, y, r) were added. */
		double enlargement(double x, double y, double r) {
			return gap(x, minX, maxX) + gap(y, minY, maxY) + gap(r, minR, maxR);
		}

		void join(Node<T> a, Node<T> b) {
			left = a;
			right = b;
			minX = Math.min(a.minX, b.minX);
			minY = Math.min(a.minY, b.minY);
			maxX = Math.max(a.maxX, b.maxX);
			maxY = Math.max(a.maxY, b.maxY);
			minR = Math.min(a.minR, b.minR);
			maxR = Math.max(a.maxR, b.maxR);
			height = 1 + Math.max(a.height, b.height);
		}

		/** Median split along the widest of x / y / r; this leaf keeps the lower half. */
		Node<T> split(int leafSize) {
			double sx = maxX - minX;
			double sy = maxY - minY;
			double sr = maxR - minR;
			int axis = sx >= sy ? 0 : 1;
			if (sr > Math.max(sx, sy)) {
				axis = 2;
			}
			sortByAxis(axis);

			int mid = count >>> 1;
			int oldCount = count;
			Node<T> other = new Node<>(leafSize);
			for (int i = mid; i < oldCount; i++) {
				int p = i * 3;
				other.append(data[p], data[p + 1], data[p + 2], value(i));
				values[i] = null;
			}

			count = mid;
			minX = maxX = data[0];
			minY = maxY = data[1];
			minR = maxR = data[2];
			for (int i = 1; i < mid; i++) {
				int p = i * 3;
				expand(data[p], data[p + 1], data[p + 2]);
			}
			return new Node<>(this, other);
		}

		/** Insertion sort by one axis (only during splits). */
		private void sortByAxis(int axis) {
			final double[] d = data;
			final Object[] v = values;
			for (int i = 1; i < count; i++) {
				int p = i * 3;
				double key = d[p + axis];
				if (d[p - 3 + axis] <= key) {
					continue;
				}
				double x = d[p], y = d[p + 1], r = d[p + 2];
				Object value = v[i];
				int j = i;
				do {
					int dst = j * 3;
					int src = dst - 3;
					d[dst] = d[src];
					d[dst + 1] = d[src + 1];
					d[dst + 2] = d[src + 2];
					v[j] = v[j - 1];
					j--;
				} while (j > 0 && d[(j - 1) * 3 + axis] > key);
				int dst = j * 3;
				d[dst] = x;
				d[dst + 1] = y;
				d[dst + 2] = r;
				v[j] = value;
			}
		}
	}

	// ------------------------------------------------------------------
	// Result
	// ------------------------------------------------------------------

	/**
	 * A nearest-circle result. May be reused across calls via
	 * {@link CircleIndex#nearest(double, double, Nearest)}.
	 *
	 * @param <T> stored value type
	 */
	public static final class Nearest<T> {
		/** Value associated with the circle. */
		public T value;
		/** Circle centre x. */
		public double cx;
		/** Circle centre y. */
		public double cy;
		/** Circle radius. */
		public double cr;
		/** Embedded metric distance {@code hypot(q - c) + (maxR - r)}. */
		public double metricDist;
		/** Signed clearance {@code hypot(q - c) - r}; negative when inside. */
		public double clearance;

		private void set(Node<T> n, int p, double distance, double R) {
			double[] data = n.data;
			cx = data[p];
			cy = data[p + 1];
			cr = data[p + 2];
			value = n.value(p / 3);
			clearance = distance - cr;
			metricDist = distance + (R - cr);
		}
	}
}
