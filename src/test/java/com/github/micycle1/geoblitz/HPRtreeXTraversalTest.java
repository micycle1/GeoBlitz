package com.github.micycle1.geoblitz;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.SplittableRandom;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicInteger;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;

/**
 * Traversal correctness of {@link HPRtreeX}: envelope queries, early exit,
 * thread safety and reentrancy, point-min queries, nearest neighbour and range
 * queries, each checked against brute force over trees of several depths.
 */
class HPRtreeXTraversalTest {

	private static final int[] SIZES = { 0, 1, 7, 16, 17, 100, 256, 257, 5_000, 70_000 };

	private static final class Box {
		final int id;
		final Envelope env;

		Box(int id, Envelope env) {
			this.id = id;
			this.env = env;
		}
	}

	private static List<Box> boxes(int n, long seed) {
		SplittableRandom r = new SplittableRandom(seed);
		List<Box> out = new ArrayList<>(n);
		for (int i = 0; i < n; i++) {
			double x = r.nextDouble(0, 1000), y = r.nextDouble(0, 1000);
			double w = r.nextDouble(0, 20), h = r.nextDouble(0, 20);
			out.add(new Box(i, new Envelope(x, x + w, y, y + h)));
		}
		return out;
	}

	private static HPRtreeX<Box> tree(List<Box> boxes) {
		return tree(boxes, 16);
	}

	private static HPRtreeX<Box> tree(List<Box> boxes, int capacity) {
		HPRtreeX<Box> t = new HPRtreeX<>(capacity);
		for (Box b : boxes) {
			t.insert(b.env, b);
		}
		t.build();
		return t;
	}

	@Test
	void envelopeQueryMatchesBruteForce() {
		for (int cap : new int[] { 2, 3, 16, 17 }) {
			for (int n : SIZES) {
				envelopeQueryMatchesBruteForce(n, cap);
			}
		}
	}

	private static void envelopeQueryMatchesBruteForce(int n, int cap) {
		{
			List<Box> bs = boxes(n, n);
			HPRtreeX<Box> t = tree(bs, cap);
			SplittableRandom r = new SplittableRandom(1);
			for (int q = 0; q < 200; q++) {
				double x = r.nextDouble(-50, 1050), y = r.nextDouble(-50, 1050), s = r.nextDouble(0, 100);
				Envelope e = new Envelope(x, x + s, y, y + s);
				Set<Integer> expected = new HashSet<>();
				for (Box b : bs) {
					if (b.env.intersects(e)) {
						expected.add(b.id);
					}
				}
				Set<Integer> actual = new HashSet<>();
				for (Box b : t.query(e)) {
					assertTrue(actual.add(b.id), "duplicate result");
				}
				assertEquals(expected, actual, "n=" + n + " cap=" + cap);
			}
			// node bounds: every item lies within the union of the top-level nodes
			Envelope[] nodes = t.getBounds();
			Envelope ext = new Envelope();
			for (Box b : bs) {
				ext.expandToInclude(b.env);
			}
			if (n <= cap) {
				assertEquals(0, nodes.length);
			} else {
				Envelope top = new Envelope();
				for (Envelope e : nodes) {
					assertTrue(ext.contains(e));
					top.expandToInclude(e);
				}
				assertEquals(ext, top);
			}
		}
	}

	@Test
	void capacityBelowTwoIsRejected() {
		assertThrows(IllegalArgumentException.class, () -> new HPRtreeX<Box>(1));
		assertThrows(IllegalArgumentException.class, () -> new HPRtreeX<Box>(0));
	}

	@Test
	void itemsIsUnmodifiableAndBuilds() {
		List<Box> bs = boxes(100, 1);
		HPRtreeX<Box> t = new HPRtreeX<>();
		for (Box b : bs) {
			t.insert(b.env, b);
		}
		List<Box> items = t.items(); // before an explicit build
		assertEquals(ids(bs), ids(items));
		assertThrows(UnsupportedOperationException.class, () -> items.set(0, bs.get(1)));
		assertEquals(0, new HPRtreeX<Box>().items().size());
		assertEquals(0, new HPRtreeX<Box>().getBounds().length);
	}

	@Test
	void visitorStopsImmediately() {
		HPRtreeX<Box> t = tree(boxes(5_000, 3));
		Envelope all = new Envelope(-1, 2000, -1, 2000);
		for (int k = 1; k <= 40; k++) {
			AtomicInteger visits = new AtomicInteger();
			final int limit = k;
			t.query(all, b -> visits.incrementAndGet() < limit);
			assertEquals(k, visits.get());
		}
	}

	@Test
	void concurrentEarlyExitQueriesAreIndependent() throws Exception {
		HPRtreeX<Box> t = tree(boxes(20_000, 4));
		Envelope all = new Envelope(-1, 2000, -1, 2000);
		ExecutorService ex = Executors.newFixedThreadPool(8);
		try {
			List<Future<Boolean>> fs = new ArrayList<>();
			for (int th = 0; th < 8; th++) {
				final boolean stopEarly = th % 2 == 0;
				fs.add(ex.submit(() -> {
					for (int i = 0; i < 2_000; i++) {
						AtomicInteger visits = new AtomicInteger();
						t.query(all, b -> !stopEarly || visits.incrementAndGet() < 3);
						if (stopEarly && visits.get() != 3) {
							return false;
						}
						if (!stopEarly && t.query(all).size() != 20_000) {
							return false;
						}
					}
					return true;
				}));
			}
			for (Future<Boolean> f : fs) {
				assertTrue(f.get(60, TimeUnit.SECONDS));
			}
		} finally {
			ex.shutdownNow();
		}
	}

	@Test
	void nestedQueriesFromVisitor() {
		List<Box> bs = boxes(3_000, 5);
		HPRtreeX<Box> t = tree(bs);
		Envelope all = new Envelope(-1, 2000, -1, 2000);
		AtomicInteger outer = new AtomicInteger();
		t.query(all, b -> {
			// inner early-exit query must not terminate the outer one
			t.query(b.env, other -> false);
			outer.incrementAndGet();
			return true;
		});
		assertEquals(bs.size(), outer.get());

		// nested range and NN queries from inside distance callbacks
		Coordinate q = new Coordinate(500, 500);
		HPRtreeX.DistanceToItem<Box> d = (c, b) -> b.env.distance(new Envelope(c));
		List<Box> expected = t.rangeQuery(q, 50, d);
		List<Box> nested = t.rangeQuery(q, 50, (c, b) -> {
			assertEquals(t.nearestNeighbor(c, d).id, t.nearestNeighbor(c, d).id);
			t.rangeQuery(new Coordinate(b.env.getMinX(), b.env.getMinY()), 10, d);
			return d.distance(c, b);
		});
		assertEquals(ids(expected), ids(nested));
	}

	@Test
	void queryPointMinMatchesBruteForce() {
		for (int n : SIZES) {
			List<Box> bs = boxes(n, 10 + n);
			HPRtreeX<Box> t = tree(bs);
			HPRtreeX.PointEvaluator<Box> eval = (b, x, y) -> 1 + b.id % 7;
			SplittableRandom r = new SplittableRandom(2);
			for (int q = 0; q < 500; q++) {
				double x = r.nextDouble(-10, 1030), y = r.nextDouble(-10, 1030);
				int expected = 99;
				int expectedLb = 99;
				for (Box b : bs) {
					if (b.env.contains(x, y)) {
						expected = Math.min(expected, 1 + b.id % 7);
						expectedLb = Math.min(expectedLb, Math.max(3, 1 + b.id % 7));
					}
				}
				assertEquals(expected, t.queryPointMin(x, y, eval, 99, 1), "n=" + n);
				// a lower bound that is reached stops early but returns the bound
				int lb = t.queryPointMin(x, y, (b, px, py) -> Math.max(3, 1 + b.id % 7), 99, 3);
				assertEquals(expectedLb, lb);
			}
			assertEquals(0, t.queryPointMin(500, 500, eval, 0, 0));
		}
	}

	@Test
	void nearestAndRangeMatchBruteForce() {
		for (int cap : new int[] { 2, 3, 16 })
		for (int n : SIZES) {
			List<Box> bs = boxes(n, 20 + n);
			HPRtreeX<Box> t = tree(bs, cap);
			HPRtreeX.DistanceToItem<Box> d = (c, b) -> b.env.distance(new Envelope(c));
			HPRtreeX.DistanceToItem<Box> dSq = (c, b) -> {
				double v = b.env.distance(new Envelope(c));
				return v * v;
			};
			SplittableRandom r = new SplittableRandom(3);
			for (int q = 0; q < 200; q++) {
				Coordinate c = new Coordinate(r.nextDouble(-100, 1100), r.nextDouble(-100, 1100));
				double best = Double.POSITIVE_INFINITY;
				Set<Integer> within = new HashSet<>();
				for (Box b : bs) {
					double v = d.distance(c, b);
					best = Math.min(best, v);
					if (v <= 40) {
						within.add(b.id);
					}
				}
				if (n == 0) {
					assertEquals(null, t.nearestNeighbor(c, d));
				} else {
					assertEquals(best, d.distance(c, t.nearestNeighbor(c, d)), 0.0);
					assertEquals(best, d.distance(c, t.nearestNeighborSq(c, dSq)), 0.0);
				}
				assertEquals(within, ids(t.rangeQuery(c, 40, d)));
				assertEquals(within, ids(t.rangeQuerySq(c, 1600, dSq)));
			}
		}
	}

	private static Set<Integer> ids(List<Box> bs) {
		Set<Integer> s = new HashSet<>();
		for (Box b : bs) {
			s.add(b.id);
		}
		return s;
	}
}
