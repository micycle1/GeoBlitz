package com.github.micycle1.geoblitz;

import java.util.ArrayList;
import java.util.List;
import java.util.SplittableRandom;
import java.util.concurrent.TimeUnit;

import org.locationtech.jts.algorithm.locate.PointOnGeometryLocator;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.Polygon;
import org.openjdk.jmh.annotations.Benchmark;
import org.openjdk.jmh.annotations.BenchmarkMode;
import org.openjdk.jmh.annotations.Fork;
import org.openjdk.jmh.annotations.Level;
import org.openjdk.jmh.annotations.Measurement;
import org.openjdk.jmh.annotations.Mode;
import org.openjdk.jmh.annotations.OperationsPerInvocation;
import org.openjdk.jmh.annotations.OutputTimeUnit;
import org.openjdk.jmh.annotations.Param;
import org.openjdk.jmh.annotations.Scope;
import org.openjdk.jmh.annotations.Setup;
import org.openjdk.jmh.annotations.State;
import org.openjdk.jmh.annotations.Warmup;
import org.openjdk.jmh.infra.Blackhole;

/**
 * Query throughput and build time of the single-polygon Y-stripes locator over
 * several workloads (concave, many holes, vertically oscillating).
 */
@State(Scope.Benchmark)
@BenchmarkMode(Mode.Throughput)
@OutputTimeUnit(TimeUnit.MILLISECONDS)
@Warmup(iterations = 3, time = 1)
@Measurement(iterations = 5, time = 1)
@Fork(value = 1, jvmArgsAppend = { "-Xms2g", "-Xmx2g" })
public class BenchmarkYStripesPolygon {

	static final GeometryFactory GF = new GeometryFactory();
	static final int NUM_POINTS = 50_000;

	@Param({ "concave1k", "concave100k", "holes2500", "zigzag10k" })
	public String shape;

	Polygon polygon;
	Coordinate[] pts;
	PointOnGeometryLocator locator;

	@Setup(Level.Trial)
	public void setup() {
		polygon = makeShape(shape);
		locator = new YStripesPointInPolygonLocator(polygon);
		pts = randomPoints(polygon.getEnvelopeInternal(), NUM_POINTS, 42);
	}

	static Polygon makeShape(String shape) {
		switch (shape) {
			case "concave1k":
				return (Polygon) GeomMaker.make(1_000, 42);
			case "concave100k":
				return (Polygon) GeomMaker.make(100_000, 42);
			case "holes2500":
				return holes(50, 8);
			case "zigzag10k":
				return zigzag(5_000);
			default:
				throw new IllegalArgumentException(shape);
		}
	}

	/** Square with a k*k grid of small (non-overlapping) polygonal holes. */
	static Polygon holes(int k, int segs) {
		double size = 1000, cell = size / k, r = cell * 0.3;
		LinearRing shell = GF.createLinearRing(new Coordinate[] { new Coordinate(0, 0), new Coordinate(size, 0), new Coordinate(size, size),
				new Coordinate(0, size), new Coordinate(0, 0) });
		List<LinearRing> hs = new ArrayList<>();
		for (int i = 0; i < k; i++) {
			for (int j = 0; j < k; j++) {
				double cx = (i + 0.5) * cell, cy = (j + 0.5) * cell;
				Coordinate[] c = new Coordinate[segs + 1];
				for (int s = 0; s < segs; s++) {
					double a = 2 * Math.PI * s / segs;
					c[s] = new Coordinate(cx + r * Math.cos(a), cy + r * Math.sin(a));
				}
				c[segs] = c[0];
				hs.add(GF.createLinearRing(c));
			}
		}
		return GF.createPolygon(shell, hs.toArray(new LinearRing[0]));
	}

	/** Comb polygon: flat bottom, top sawtooth with teeth spanning 90% of height. */
	static Polygon zigzag(int teeth) {
		double w = 1000, h = 1000;
		List<Coordinate> c = new ArrayList<>();
		c.add(new Coordinate(0, 0));
		c.add(new Coordinate(w, 0));
		double dx = w / teeth;
		for (int t = teeth; t > 0; t--) {
			double x = t * dx;
			c.add(new Coordinate(x, h));
			c.add(new Coordinate(x - dx / 2, 0.1 * h));
		}
		c.add(new Coordinate(0, h));
		c.add(new Coordinate(0, 0));
		return GF.createPolygon(c.toArray(new Coordinate[0]));
	}

	static Coordinate[] randomPoints(Envelope env, int n, long seed) {
		SplittableRandom rnd = new SplittableRandom(seed);
		double w = env.getWidth(), h = env.getHeight();
		Coordinate[] out = new Coordinate[n];
		for (int i = 0; i < n; i++) {
			out[i] = new Coordinate(rnd.nextDouble(env.getMinX() - 0.1 * w, env.getMaxX() + 0.1 * w),
					rnd.nextDouble(env.getMinY() - 0.1 * h, env.getMaxY() + 0.1 * h));
		}
		return out;
	}

	@Benchmark
	@OperationsPerInvocation(NUM_POINTS)
	public void query(Blackhole bh) {
		for (Coordinate c : pts) {
			bh.consume(locator.locate(c));
		}
	}

	@Benchmark
	@BenchmarkMode(Mode.AverageTime)
	@OutputTimeUnit(TimeUnit.MICROSECONDS)
	public Object build() {
		return new YStripesPointInPolygonLocator(polygon);
	}
}
