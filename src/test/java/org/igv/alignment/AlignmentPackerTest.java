package org.igv.alignment;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.igv.AbstractHeadlessTest;
import org.igv.feature.Range;
import org.igv.prefs.Constants;
import org.igv.prefs.IGVPreferences;
import org.igv.prefs.PreferencesManager;
import org.igv.track.Track;
import org.junit.Test;

import java.util.*;

import static org.junit.Assert.*;

public class AlignmentPackerTest extends AbstractHeadlessTest {

    @Test
    public void testDenseAndSparseBucketCollectionPolling() {
        Range range = new Range("chr1", 0, 20);
        verifyBucketCollection(new AlignmentPacker.DenseBucketCollection(20, range));
        verifyBucketCollection(new AlignmentPacker.SparseBucketCollection(range));
    }

    private void verifyBucketCollection(AlignmentPacker.BucketCollection collection) {
        SAMFileHeader header = createHeader(1000);
        Alignment r1 = createRead(header, "r1", 3, "10M");
        Alignment r2 = createRead(header, "r2", 3, "20M");
        Alignment r3 = createRead(header, "r3", 11, "10M");

        // Multi-read bucket promotes to PriorityQueue and returns longest read first
        collection.add(2, r1);
        collection.add(2, r2);
        // Singleton bucket avoids PriorityQueue allocation
        collection.add(10, r3);
        collection.finishedAdding();

        // Negative bucketNumber clamps cleanly to the first occupied bucket
        assertSame(r2, collection.pollNext(-3));
        assertSame(r1, collection.pollNext(0));

        // Advances past empty buckets to singleton bucket 10 and drains it
        assertSame(r3, collection.pollNext(2));

        assertNull(collection.pollNext(0));
        assertNull(collection.pollNext(100));
    }

    @Test
    public void testPackAlignmentsSortedEqualStartAndOutOfOrder() {
        SAMFileHeader header = createHeader(2000);

        // Equal-start reads with distinct lengths (short before long) plus downstream singleton reads
        List<Alignment> sorted = Arrays.asList(
                createRead(header, "s_short", 101, "20M"),
                createRead(header, "s_long", 101, "50M"),
                createRead(header, "s_mid", 101, "35M"),
                createRead(header, "d1", 123, "20M"),
                createRead(header, "d2", 138, "20M"),
                createRead(header, "d3", 153, "20M")
        );

        AlignmentInterval sortedInterval = new AlignmentInterval(
                "chr1", 0, 2000, sorted, EmptyAlignmentCounts.getInstance(), null, null, null);
        RenderOptions options = new RenderOptions(null);
        List<Row> sortedRows = new AlignmentPacker()
                .packAlignments(sortedInterval, options, null, Track.DisplayMode.EXPANDED)
                .get("");

        // Longest read at start=100 packs into row 0, then mid in row 1, then short in row 2
        assertEquals(3, sortedRows.size());
        assertEquals(List.of("s_long", "d3"), readNames(sortedRows.get(0)));
        assertEquals(List.of("s_mid", "d2"), readNames(sortedRows.get(1)));
        assertEquals(List.of("s_short", "d1"), readNames(sortedRows.get(2)));
        assertNonOverlapping(sortedRows);

        // Out-of-order input (same reads, keeping min-start anchor at index 0) packs identically
        List<Alignment> outOfOrder = Arrays.asList(
                sorted.get(0),
                sorted.get(5),
                sorted.get(2),
                sorted.get(3),
                sorted.get(1),
                sorted.get(4)
        );
        AlignmentInterval outOfOrderInterval = new AlignmentInterval(
                "chr1", 0, 2000, outOfOrder, EmptyAlignmentCounts.getInstance(), null, null, null);
        List<Row> outOfOrderRows = new AlignmentPacker()
                .packAlignments(outOfOrderInterval, options, null, Track.DisplayMode.EXPANDED)
                .get("");

        assertEquals(sortedRows.size(), outOfOrderRows.size());
        for (int i = 0; i < sortedRows.size(); i++) {
            assertEquals(readNames(sortedRows.get(i)), readNames(outOfOrderRows.get(i)));
        }
        assertNonOverlapping(outOfOrderRows);

        // Equal-start, equal-length reads preserve exact PriorityQueue tie-breaking order
        List<Alignment> equalLen = Arrays.asList(
                createRead(header, "eq1", 101, "30M"),
                createRead(header, "eq2", 101, "30M"),
                createRead(header, "eq3", 101, "30M")
        );
        AlignmentInterval equalLenInterval = new AlignmentInterval(
                "chr1", 0, 2000, equalLen, EmptyAlignmentCounts.getInstance(), null, null, null);
        List<Row> equalLenRows = new AlignmentPacker()
                .packAlignments(equalLenInterval, options, null, Track.DisplayMode.EXPANDED)
                .get("");

        assertEquals(3, equalLenRows.size());
        assertEquals(List.of("eq1"), readNames(equalLenRows.get(0)));
        assertEquals(List.of("eq3"), readNames(equalLenRows.get(1)));
        assertEquals(List.of("eq2"), readNames(equalLenRows.get(2)));
    }

    private static List<String> readNames(Row row) {
        List<String> names = new ArrayList<>(row.alignments.size());
        for (Alignment al : row.alignments) {
            names.add(al.getReadName());
        }
        return names;
    }

    @Test
    public void testPackAlignmentsSparseSpanOverTenMb() {
        int farStart = AlignmentPacker.tenMB + 2_000_000;
        SAMFileHeader header = createHeader(farStart + 1000);

        List<Alignment> alignments = Arrays.asList(
                createRead(header, "near1", 101, "50M"),
                createRead(header, "near2", 121, "50M"),
                createRead(header, "near3", 201, "50M"),
                createRead(header, "far1", farStart + 1, "50M"),
                createRead(header, "far2", farStart + 11, "50M")
        );

        AlignmentInterval interval = new AlignmentInterval(
                "chr1", 0, farStart + 1000, alignments, EmptyAlignmentCounts.getInstance(), null, null, null);
        RenderOptions options = new RenderOptions(null);

        PackedAlignments packed = new AlignmentPacker().packAlignments(
                interval, options, null, Track.DisplayMode.EXPANDED);

        List<Row> rows = packed.get("");
        assertEquals(2, rows.size());
        assertEquals(3, rows.get(0).alignments.size());
        assertEquals(2, rows.get(1).alignments.size());
        assertNonOverlapping(rows);
    }

    @Test
    public void testPackAlignmentsViewAsPairs() {
        SAMFileHeader header = createHeader(1000);

        Alignment pairLeft = createPairedRead(header, "pairA", 101, 301, "50M", true);
        Alignment gapRead = createRead(header, "gap", 201, "50M");
        Alignment pairRight = createPairedRead(header, "pairA", 301, 101, "50M", false);
        Alignment trailingRead = createRead(header, "after", 353, "50M");

        List<Alignment> alignments = Arrays.asList(pairLeft, gapRead, pairRight, trailingRead);
        AlignmentInterval interval = new AlignmentInterval(
                "chr1", 0, 1000, alignments, EmptyAlignmentCounts.getInstance(), null, null, null);
        RenderOptions options = new RenderOptions(null);
        options.setViewPairs(true);

        PackedAlignments packed = new AlignmentPacker().packAlignments(
                interval, options, null, Track.DisplayMode.EXPANDED);

        List<Row> rows = packed.get("");
        assertEquals(2, rows.size());

        // Row 0 holds the paired alignment [100, 350) followed by trailingRead [352, 402)
        assertEquals(2, rows.get(0).alignments.size());
        Alignment first = rows.get(0).alignments.get(0);
        assertTrue(first instanceof PairedAlignment);
        assertEquals(100, first.getStart());
        assertEquals(350, first.getEnd());
        assertEquals("after", rows.get(0).alignments.get(1).getReadName());

        // Gap read [200, 250) overlaps the pair span and must move to row 1
        assertEquals(1, rows.get(1).alignments.size());
        assertEquals("gap", rows.get(1).alignments.get(0).getReadName());
        assertNonOverlapping(rows);
    }

    @Test
    public void testPackAlignmentsSoftClipNearCoordinateZero() {
        IGVPreferences prefs = PreferencesManager.getPreferences();
        String prev = prefs.get(Constants.SAM_SHOW_SOFT_CLIPPED);
        prefs.put(Constants.SAM_SHOW_SOFT_CLIPPED, true);
        try {
            SAMFileHeader header = createHeader(1000);
            // First read starts at 0; second read soft-clips before coordinate 0 (start = -6)
            Alignment edgeRead = createRead(header, "edge", 1, "20M");
            Alignment softClipped = createRead(header, "softclip", 5, "10S20M");
            Alignment downstream = createRead(header, "downstream", 31, "20M");

            assertTrue(softClipped.getStart() < 0);

            List<Alignment> alignments = Arrays.asList(edgeRead, softClipped, downstream);
            AlignmentInterval interval = new AlignmentInterval(
                    "chr1", 0, 1000, alignments, EmptyAlignmentCounts.getInstance(), null, null, null);
            RenderOptions options = new RenderOptions(null);

            PackedAlignments packed = new AlignmentPacker().packAlignments(
                    interval, options, null, Track.DisplayMode.EXPANDED);

            List<Row> rows = packed.get("");
            assertEquals(2, rows.size());

            Set<String> packedNames = new HashSet<>();
            for (Row row : rows) {
                for (Alignment al : row.alignments) {
                    packedNames.add(al.getReadName());
                }
            }
            assertEquals(Set.of("edge", "softclip", "downstream"), packedNames);
            assertNonOverlapping(rows);
        } finally {
            prefs.put(Constants.SAM_SHOW_SOFT_CLIPPED, prev);
        }
    }

    private static void assertNonOverlapping(List<Row> rows) {
        for (Row row : rows) {
            int prevEnd = Integer.MIN_VALUE;
            for (Alignment al : row.alignments) {
                if (prevEnd != Integer.MIN_VALUE) {
                    assertTrue(al.getStart() >= prevEnd + AlignmentPacker.MIN_ALIGNMENT_SPACING);
                }
                prevEnd = al.getEnd();
            }
        }
    }

    private static SAMFileHeader createHeader(int contigLength) {
        SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", contigLength));
        return header;
    }

    private static SAMAlignment createRead(SAMFileHeader header, String name, int start1Based, String cigar) {
        SAMRecord record = new SAMRecord(header);
        record.setReadName(name);
        record.setReferenceName("chr1");
        record.setAlignmentStart(start1Based);
        record.setCigarString(cigar);
        int readLen = record.getCigar().getReadLength();
        record.setReadString("A".repeat(readLen));
        record.setBaseQualityString("I".repeat(readLen));
        return new SAMAlignment(record);
    }

    private static SAMAlignment createPairedRead(SAMFileHeader header, String name, int start1Based,
                                                 int mateStart1Based, String cigar, boolean firstOfPair) {
        SAMRecord record = new SAMRecord(header);
        record.setReadName(name);
        record.setReferenceName("chr1");
        record.setAlignmentStart(start1Based);
        record.setCigarString(cigar);
        int readLen = record.getCigar().getReadLength();
        record.setReadString("A".repeat(readLen));
        record.setBaseQualityString("I".repeat(readLen));
        record.setReadPairedFlag(true);
        record.setProperPairFlag(true);
        record.setMateReferenceName("chr1");
        record.setMateAlignmentStart(mateStart1Based);
        record.setMateUnmappedFlag(false);
        record.setFirstOfPairFlag(firstOfPair);
        record.setSecondOfPairFlag(!firstOfPair);
        return new SAMAlignment(record);
    }
}
