package com.github.micycle1.geoblitz;

import java.util.List;
import java.util.concurrent.TimeUnit;

import org.locationtech.jts.algorithm.locate.PointOnGeometryLocator;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.MultiPolygon;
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

/** Multi-polygon area locator query throughput (R-tree + per-polygon Y-stripes). */
@State(Scope.Benchmark)
@BenchmarkMode(Mode.Throughput)
@OutputTimeUnit(TimeUnit.MILLISECONDS)
@Warmup(iterations = 3, time = 1)
@Measurement(iterations = 5, time = 1)
@Fork(value = 1, jvmArgsAppend = { "-Xms2g", "-Xmx2g" })
public class BenchmarkYStripesAreaLocator {

	static final int Q = 50_000;

	/** number of disk polygons (radius 5, 8 segs/quadrant) in a 1000x1000 box */
	@Param({ "12", "1000", "20000" })
	public int comps;

	PointOnGeometryLocator locator;
	Coordinate[] pts;

	@Setup(Level.Trial)
	public void setup() {
		List<Polygon> ps = GeomMaker.makeRandomBufferedPoints(comps, 5, 8, 42, new Envelope(0, 1000, 0, 1000));
		MultiPolygon mp = new GeometryFactory().createMultiPolygon(ps.toArray(new Polygon[0]));
		locator = new YStripesPointInAreaLocator(mp);
		pts = BenchmarkYStripesPolygon.randomPoints(mp.getEnvelopeInternal(), Q, 7);
	}

	@Benchmark
	@OperationsPerInvocation(Q)
	public void locate(Blackhole bh) {
		for (Coordinate c : pts) {
			bh.consume(locator.locate(c));
		}
	}
}
