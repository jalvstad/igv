package org.igv.alignment;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.igv.AbstractHeadlessTest;
import org.junit.After;
import org.junit.Before;
import org.junit.Test;

import java.util.List;

import static org.junit.Assert.*;

public class InsertionManagerTest extends AbstractHeadlessTest {

    @Before
    @After
    public void clearManager() {
        InsertionManager.getInstance().clear();
    }

    @Test
    public void testProcessAndQueryInsertions() {
        SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", 10000));

        // Null chromosome name returns null without throwing
        InsertionManager mgr = InsertionManager.getInstance();
        assertNull(mgr.getInsertions(null, 0, 1000));

        // No insertions -> should not create an entry for chr1
        SAMAlignment plain = createAlignment(header, "plain", 100, "10M", "ACGTACGTAC");
        mgr.processAlignments("chr1", List.of(plain));
        assertNull(mgr.getInsertions("chr1", 0, 1000));

        // Two reads with insertions at the same 0-based position (104): sizes 3 and 8 -> max is 8
        // Plus a third read with an insertion at 500 of size 4
        SAMAlignment insSmall = createAlignment(header, "ins1", 100, "5M3I5M", "ACGTAAAACGTAC");
        SAMAlignment insLarge = createAlignment(header, "ins2", 100, "5M8I5M", "ACGTAAAAAAAAACGTAC");
        SAMAlignment insFar = createAlignment(header, "ins3", 500, "5M4I5M", "ACGTAATTACGTAC");

        mgr.processAlignments("chr1", List.of(plain, insSmall, insLarge, insFar));

        List<InsertionMarker> near = mgr.getInsertions("chr1", 100, 120);
        assertNotNull(near);
        assertEquals(1, near.size());
        assertEquals(104, near.get(0).position);
        assertEquals(8, near.get(0).size);

        // Large insertion starting before window start still overlaps when position + size >= start
        List<InsertionMarker> overlap = mgr.getInsertions("chr1", 110, 120);
        assertEquals(1, overlap.size());
        assertEquals(104, overlap.get(0).position);

        // Window containing both insertions
        List<InsertionMarker> both = mgr.getInsertions("chr1", 0, 600);
        assertEquals(2, both.size());
    }

    private static SAMAlignment createAlignment(SAMFileHeader header, String name, int start1Based,
                                                String cigar, String seq) {
        SAMRecord record = new SAMRecord(header);
        record.setReadName(name);
        record.setReferenceName("chr1");
        record.setAlignmentStart(start1Based);
        record.setCigarString(cigar);
        record.setReadString(seq);
        record.setBaseQualityString("I".repeat(seq.length()));
        return new SAMAlignment(record);
    }
}
