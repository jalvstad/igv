package org.igv.alignment;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import org.igv.AbstractHeadlessTest;
import org.igv.feature.Chromosome;
import org.igv.feature.genome.Genome;
import org.igv.feature.genome.GenomeManager;
import org.igv.feature.genome.Sequence;
import org.igv.feature.genome.load.GenomeConfig;
import org.igv.prefs.Constants;
import org.igv.prefs.PreferencesManager;
import org.igv.track.RenderContext;
import org.igv.ui.panel.ReferenceFrame;
import org.igv.util.ResourceLocator;
import org.igv.util.TestUtils;
import org.junit.After;
import org.junit.Before;
import org.junit.Test;

import java.awt.*;
import java.awt.image.BufferedImage;
import java.util.*;
import java.util.List;
import java.util.concurrent.atomic.AtomicInteger;

import static org.junit.Assert.*;

public class AlignmentRendererTest extends AbstractHeadlessTest {

    private static final int CHR_LEN = 2000;
    private static final byte[] ALPHABET = {'A', 'C', 'G', 'T'};

    private Genome prevGenome;
    private byte[] refBases;
    private CountingGenome countingGenome;
    private AlignmentTrack track;
    private AlignmentRenderer renderer;
    private SAMFileHeader header;

    static class InMemorySequence implements Sequence {
        private final byte[] bases;
        private final List<Chromosome> chromosomes;

        InMemorySequence(byte[] bases) {
            this.bases = bases;
            this.chromosomes = Collections.singletonList(new Chromosome(0, "chr1", bases.length));
        }

        @Override
        public byte[] getSequence(String chr, int start, int end) {
            if (!"chr1".equals(chr) || start >= bases.length || end <= 0) return null;
            int s = Math.max(0, start);
            int e = Math.min(bases.length, end);
            byte[] out = new byte[end - start];
            if (e > s) {
                System.arraycopy(bases, s, out, s - start, e - s);
            }
            return out;
        }

        @Override
        public byte getBase(String chr, int position) {
            if (!"chr1".equals(chr) || position < 0 || position >= bases.length) return 0;
            return bases[position];
        }

        @Override
        public List<String> getChromosomeNames() {
            return Collections.singletonList("chr1");
        }

        @Override
        public int getChromosomeLength(String chrname) {
            return "chr1".equals(chrname) ? bases.length : 0;
        }

        @Override
        public List<Chromosome> getChromosomes() {
            return chromosomes;
        }

        @Override
        public boolean hasChromosomes() {
            return true;
        }
    }

    static class CountingGenome extends Genome {
        final AtomicInteger getSequenceCalls = new AtomicInteger();

        CountingGenome(GenomeConfig config) throws Exception {
            super(config);
        }

        CountingGenome(String id, List<Chromosome> chromosomes) {
            super(id, chromosomes);
        }

        @Override
        public byte[] getSequence(String chr, int start, int end) {
            getSequenceCalls.incrementAndGet();
            return super.getSequence(chr, start, end);
        }
    }

    @Before
    public void setUpRenderer() throws Exception {
        prevGenome = GenomeManager.getInstance().getCurrentGenome();
        refBases = new byte[CHR_LEN];
        Random rng = new Random(12345);
        for (int i = 0; i < CHR_LEN; i++) {
            refBases[i] = ALPHABET[rng.nextInt(4)];
        }
        // Place deterministic CG motifs for bisulfite tests
        for (int i = 200; i < 600; i += 10) {
            refBases[i] = 'C';
            refBases[i + 1] = 'G';
        }

        GenomeConfig config = new GenomeConfig();
        config.id = "renderer-test";
        config.setName("renderer-test");
        config.setSequence(new InMemorySequence(refBases));
        countingGenome = new CountingGenome(config);
        GenomeManager.getInstance().setCurrentGenome(countingGenome);

        ResourceLocator locator = new ResourceLocator(TestUtils.DATA_DIR + "bam/gstt1_sample.bam");
        AlignmentDataManager adm = new AlignmentDataManager(locator, countingGenome);
        track = new AlignmentTrack(locator, adm, countingGenome);
        renderer = new AlignmentRenderer(track);

        header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", CHR_LEN));
    }

    @After
    public void tearDownRenderer() {
        GenomeManager.getInstance().setCurrentGenome(prevGenome);
    }

    private Alignment createRead(String name, int start0, String cigar, byte[] bases) {
        SAMRecord rec = new SAMRecord(header);
        rec.setReadName(name);
        rec.setReferenceName("chr1");
        rec.setAlignmentStart(start0 + 1);
        rec.setCigarString(cigar);
        rec.setReadBases(bases);
        byte[] quals = new byte[bases.length];
        Arrays.fill(quals, (byte) 35);
        rec.setBaseQualities(quals);
        rec.setMappingQuality(60);
        return new SAMAlignment(rec);
    }

    private byte[] copyWithMismatches(int start0, int len, int... mismatchOffsets) {
        byte[] seq = new byte[len];
        for (int i = 0; i < len; i++) {
            int pos = start0 + i;
            seq[i] = (pos >= 0 && pos < refBases.length) ? refBases[pos] : (byte) 'A';
        }
        for (int off : mismatchOffsets) {
            if (off >= 0 && off < len) {
                seq[off] = seq[off] == 'A' ? (byte) 'T' : (byte) 'A';
            }
        }
        return seq;
    }

    private int[] renderRows(List<List<Alignment>> rows,
                             AlignmentCounts counts,
                             RenderOptions options,
                             int viewStart,
                             int viewEnd,
                             int width,
                             int rowHeight,
                             Rectangle graphicsClip,
                             boolean useFrameSlice) {
        int height = rows.size() * rowHeight;
        BufferedImage img = new BufferedImage(width, height, BufferedImage.TYPE_INT_ARGB);
        Graphics2D g = img.createGraphics();
        if (graphicsClip != null) {
            g.setClip(graphicsClip);
        }
        ReferenceFrame frame = new ReferenceFrame("test");
        frame.setBounds(0, width);
        frame.jumpTo("chr1", viewStart, viewEnd);
        Rectangle fullRect = new Rectangle(0, 0, width, height);
        RenderContext ctx = new RenderContext(null, g, frame, fullRect, fullRect, fullRect);

        AlignmentRenderer.ReferenceSlice slice = useFrameSlice
                ? renderer.fetchReferenceSlice(ctx, fullRect, rowHeight, options)
                : null;

        for (int r = 0; r < rows.size(); r++) {
            Rectangle rowRect = new Rectangle(0, r * rowHeight, width, rowHeight);
            renderer.renderAlignments(rows.get(r), counts, ctx, rowRect, options, slice);
        }
        ctx.dispose();
        g.dispose();
        return img.getRGB(0, 0, width, height, null, 0, width);
    }

    @Test
    public void testPerFrameSlicePixelIdenticalAndSingleFetch() {
        RenderOptions options = new RenderOptions(track);
        options.setShowMismatches(true);
        options.setShowAllBases(false);

        List<List<Alignment>> rows = Arrays.asList(
                Arrays.asList(
                        createRead("r1", 210, "80M", copyWithMismatches(210, 80, 5, 40, 75)),
                        createRead("r2", 320, "40M5D40M", copyWithMismatches(320, 80, 10, 50))
                ),
                Arrays.asList(
                        createRead("r3", 250, "100M", copyWithMismatches(250, 100, 0, 99)),
                        createRead("r4", 420, "60M", copyWithMismatches(420, 60, 20))
                )
        );

        countingGenome.getSequenceCalls.set(0);
        int[] slicePixels = renderRows(rows, EmptyAlignmentCounts.getInstance(), options, 200, 500, 600, 14, null, true);
        assertEquals("Expected a single per-frame getSequence call", 1, countingGenome.getSequenceCalls.get());

        countingGenome.getSequenceCalls.set(0);
        int[] fallbackPixels = renderRows(rows, EmptyAlignmentCounts.getInstance(), options, 200, 500, 600, 14, null, false);
        assertTrue("Expected per-block fallback to call getSequence multiple times", countingGenome.getSequenceCalls.get() > 1);

        assertArrayEquals("Per-frame slice rendering must be pixel-identical to per-block fetching", fallbackPixels, slicePixels);
    }

    @Test
    public void testClipBoundaryStraddlingReadsPixelIdentical() {
        RenderOptions options = new RenderOptions(track);
        options.setShowMismatches(true);

        List<List<Alignment>> rows = Collections.singletonList(Arrays.asList(
                // Straddles left view/clip edge
                createRead("leftStraddle", 170, "100M", copyWithMismatches(170, 100, 10, 35, 60, 85)),
                // Straddles right clip edge
                createRead("rightStraddle", 340, "100M", copyWithMismatches(340, 100, 5, 25, 55, 90))
        ));

        // Partial repaint clip covering x=[120, 360) within 600px viewport for [200, 500)
        Rectangle partialClip = new Rectangle(120, 0, 240, 14);

        countingGenome.getSequenceCalls.set(0);
        int[] slicePixels = renderRows(rows, EmptyAlignmentCounts.getInstance(), options, 200, 500, 600, 14, partialClip, true);
        assertEquals(1, countingGenome.getSequenceCalls.get());

        int[] fallbackPixels = renderRows(rows, EmptyAlignmentCounts.getInstance(), options, 200, 500, 600, 14, partialClip, false);
        assertArrayEquals(fallbackPixels, slicePixels);
    }

    @Test
    public void testSoftClippedReadsPixelIdentical() {
        boolean prevSoftClip = PreferencesManager.getPreferences().getAsBoolean(Constants.SAM_SHOW_SOFT_CLIPPED);
        PreferencesManager.getPreferences().put(Constants.SAM_SHOW_SOFT_CLIPPED, true);
        try {
            RenderOptions options = new RenderOptions(track);
            options.setShowMismatches(true);

            byte[] seq = new byte[80];
            // 15bp left soft-clip (mix of '=' and bases), 50bp match with mismatches, 15bp right soft-clip
            Arrays.fill(seq, 0, 15, (byte) 'G');
            seq[3] = '=';
            byte[] mid = copyWithMismatches(260, 50, 10, 30);
            System.arraycopy(mid, 0, seq, 15, 50);
            Arrays.fill(seq, 65, 80, (byte) 'C');
            seq[70] = '=';

            Alignment softClipRead = createRead("softClip", 260, "15S50M15S", seq);
            assertEquals(3, softClipRead.getAlignmentBlocks().length);
            assertTrue(softClipRead.getAlignmentBlocks()[0].isSoftClip());
            assertTrue(softClipRead.getAlignmentBlocks()[2].isSoftClip());

            List<List<Alignment>> rows = Collections.singletonList(Collections.singletonList(softClipRead));

            countingGenome.getSequenceCalls.set(0);
            int[] slicePixels = renderRows(rows, EmptyAlignmentCounts.getInstance(), options, 200, 400, 600, 14, null, true);
            assertEquals(1, countingGenome.getSequenceCalls.get());

            int[] fallbackPixels = renderRows(rows, EmptyAlignmentCounts.getInstance(), options, 200, 400, 600, 14, null, false);
            assertArrayEquals(fallbackPixels, slicePixels);
        } finally {
            PreferencesManager.getPreferences().put(Constants.SAM_SHOW_SOFT_CLIPPED, prevSoftClip);
        }
    }

    @Test
    public void testReadPastChromosomeEndPixelIdentical() {
        RenderOptions options = new RenderOptions(track);
        options.setShowMismatches(true);

        // Read starts at 1960 and extends to 2040, past CHR_LEN (2000)
        List<List<Alignment>> rows = Collections.singletonList(Collections.singletonList(
                createRead("pastEnd", 1960, "80M", copyWithMismatches(1960, 80, 10, 35, 50))
        ));

        countingGenome.getSequenceCalls.set(0);
        int[] slicePixels = renderRows(rows, EmptyAlignmentCounts.getInstance(), options, 1900, 2100, 400, 14, null, true);
        assertEquals(1, countingGenome.getSequenceCalls.get());

        int[] fallbackPixels = renderRows(rows, EmptyAlignmentCounts.getInstance(), options, 1900, 2100, 400, 14, null, false);
        assertArrayEquals(fallbackPixels, slicePixels);
    }

    @Test
    public void testNullSequenceGenomeRendersCleanly() {
        boolean prevSoftClip = PreferencesManager.getPreferences().getAsBoolean(Constants.SAM_SHOW_SOFT_CLIPPED);
        PreferencesManager.getPreferences().put(Constants.SAM_SHOW_SOFT_CLIPPED, true);
        try {
            CountingGenome noSeqGenome = new CountingGenome("no-seq",
                    Collections.singletonList(new Chromosome(0, "chr1", CHR_LEN)));
            GenomeManager.getInstance().setCurrentGenome(noSeqGenome);

            List<List<Alignment>> rows = Collections.singletonList(Collections.singletonList(
                    createRead("r1", 220, "10S60M", copyWithMismatches(210, 70, 5, 25))
            ));

            RenderOptions options = new RenderOptions(track);
            options.setShowMismatches(true);
            options.setShowAllBases(false);

            noSeqGenome.getSequenceCalls.set(0);
            int[] sliceMismatches = renderRows(rows, EmptyAlignmentCounts.getInstance(), options, 200, 400, 400, 14, null, true);
            assertEquals(1, noSeqGenome.getSequenceCalls.get());
            int[] fallbackMismatches = renderRows(rows, EmptyAlignmentCounts.getInstance(), options, 200, 400, 400, 14, null, false);
            assertArrayEquals(fallbackMismatches, sliceMismatches);

            options.setShowAllBases(true);
            noSeqGenome.getSequenceCalls.set(0);
            int[] sliceAllBases = renderRows(rows, EmptyAlignmentCounts.getInstance(), options, 200, 400, 400, 14, null, true);
            assertEquals(1, noSeqGenome.getSequenceCalls.get());
            int[] fallbackAllBases = renderRows(rows, EmptyAlignmentCounts.getInstance(), options, 200, 400, 400, 14, null, false);
            assertArrayEquals(fallbackAllBases, sliceAllBases);
        } finally {
            PreferencesManager.getPreferences().put(Constants.SAM_SHOW_SOFT_CLIPPED, prevSoftClip);
        }
    }

    @Test
    public void testQuickConsensusPassesCorrectReferenceBaseAtSliceOffset() {
        RenderOptions options = new RenderOptions(track);
        options.setQuickConsensusMode(true);
        options.setShowMismatches(true);

        // Read starts at 250 inside viewport [200, 400) so refIdx != idx
        List<List<Alignment>> rows = Collections.singletonList(Collections.singletonList(
                createRead("qc", 250, "60M", copyWithMismatches(250, 60, 12, 34))
        ));

        Map<Integer, Byte> observedRefBases = new HashMap<>();
        AlignmentCounts recordingCounts = new EmptyAlignmentCounts() {
            @Override
            public boolean isConsensusMismatch(int pos, byte reference, String chr, float snpThreshold) {
                observedRefBases.put(pos, reference);
                return true;
            }
        };

        int[] slicePixels = renderRows(rows, recordingCounts, options, 200, 400, 400, 14, null, true);
        assertEquals(2, observedRefBases.size());
        assertEquals(Byte.valueOf(refBases[262]), observedRefBases.get(262));
        assertEquals(Byte.valueOf(refBases[284]), observedRefBases.get(284));

        int[] fallbackPixels = renderRows(rows, recordingCounts, options, 200, 400, 400, 14, null, false);
        assertArrayEquals(fallbackPixels, slicePixels);
    }

    @Test
    public void testBisulfiteAndNomeSeqModesRemainPixelIdentical() {
        List<List<Alignment>> rows = Collections.singletonList(Collections.singletonList(
                createRead("bis", 200, "100M", copyWithMismatches(200, 100, 10, 30, 50))
        ));

        for (AlignmentTrack.ColorOption mode : new AlignmentTrack.ColorOption[]{
                AlignmentTrack.ColorOption.BISULFITE,
                AlignmentTrack.ColorOption.NOMESEQ
        }) {
            RenderOptions options = new RenderOptions(track);
            options.setColorOption(mode);
            options.setShowMismatches(true);

            int[] slicePixels = renderRows(rows, EmptyAlignmentCounts.getInstance(), options, 200, 400, 400, 14, null, true);
            int[] fallbackPixels = renderRows(rows, EmptyAlignmentCounts.getInstance(), options, 200, 400, 400, 14, null, false);
            assertArrayEquals("Mode " + mode + " must render identically", fallbackPixels, slicePixels);
        }
    }
}
