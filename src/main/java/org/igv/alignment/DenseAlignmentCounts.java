package org.igv.alignment;

import org.igv.logging.*;

import java.util.*;

/**
 * @author jrobinso
 * @date Feb 23, 2011
 */
public class DenseAlignmentCounts extends BaseAlignmentCounts {

    private static Logger log = LogManager.getLogger(DenseAlignmentCounts.class);

    private final Set<Byte> nucleotides;
    private final Map<Byte, int[]> posCounts;
    private final Map<Byte, int[]> negCounts;
    private final Map<Byte, int[]> qualities;
    private final int[][] posCountsTable = new int[256][];
    private final int[][] negCountsTable = new int[256][];
    private final int[][] qualitiesTable = new int[256][];

    // counts
    int nPts;
    int[] posTotal;
    int[] negTotal;
    int[] del;
    int[] ins;
    private int[] totalQ;
    private int maxCount = 0;

    /**
     * We store the maximum number of counts over intervals
     * For autoscaling, doesn't have to be super precise
     */
    protected static int MAX_COUNT_INTERVAL = 100;
    protected int[] maxCounts;

    public DenseAlignmentCounts(int start, int end, AlignmentTrack.BisulfiteContext bisulfiteContext) {
        super(start, end, bisulfiteContext);

        nPts = end - start;
        nucleotides = new LinkedHashSet<>(List.of((byte) 'A', (byte) 'T', (byte) 'C', (byte) 'G', (byte) 'N'));

        posCounts = new HashMap<>();
        negCounts = new HashMap<>();
        qualities = new HashMap<>();
        for (byte nt : nucleotides) {
            int[] pc = new int[nPts];
            int[] nc = new int[nPts];
            int[] qc = new int[nPts];
            posCounts.put(nt, pc);
            negCounts.put(nt, nc);
            qualities.put(nt, qc);
            posCountsTable[nt & 0xFF] = pc;
            negCountsTable[nt & 0xFF] = nc;
            qualitiesTable[nt & 0xFF] = qc;
        }
        posTotal = new int[nPts];
        negTotal = new int[nPts];

        del = new int[nPts];
        ins = new int[nPts];
        totalQ = new int[nPts];

        maxCounts = new int[(nPts / MAX_COUNT_INTERVAL) + 1];
        log.debug("nPts: " + nPts + " maxCounts.length: " + maxCounts.length);
    }

    public int getNumberOfPoints() {
        return end - start;
    }

    public Set<Byte> getBases() {
        return nucleotides;
    }

    @Override
    public int getMaxCount(int strt, int end) {

        if (maxCounts == null || maxCounts.length == 0) return 1;

        strt = Math.max(0, strt);
        end = Math.min(getEnd(), end);
        int startMCI = Math.max(0, (strt - this.start) / MAX_COUNT_INTERVAL);
        int endMCI = Math.max(0, (end - this.start) / MAX_COUNT_INTERVAL);
        endMCI = Math.min(endMCI, maxCounts.length - 1);


        int max = 1;
        for (int mci = startMCI; mci <= endMCI; mci++) {
            if (mci >= maxCounts.length) {
                log.error("startMCI index out of range: " + mci + " startMCI=" + startMCI + "  endMCI=" + endMCI);
                return max;
            }
            max = Math.max(max, maxCounts[mci]);
        }
        return max;
    }

    public void finish() {
        // Noop
    }

    public int getTotalCount(int pos) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        } else {
            return posTotal[offset] + negTotal[offset];
        }
    }

    public int getTotalPositiveCount(int pos) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        } else {
            return posTotal[offset];
        }
    }

    public int getTotalNegativeCount(int pos) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        } else {
            return negTotal[offset];
        }
    }

    public int getTotalQuality(int pos) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        } else {
            return totalQ[offset];

        }
    }

    public int getCount(int pos, byte b) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        } else {
            b = toUpperCase(b);
            if (posCountsTable[b & 0xFF] == null || negCountsTable[b & 0xFF] == null) {
                return 0;
            }
            return posCountsTable[b & 0xFF][offset] + negCountsTable[b & 0xFF][offset];
        }
    }

    public int getNegCount(int pos, byte b) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        } else {
            b = toUpperCase(b);  //   "toUppercase"
            return negCountsTable[b & 0xFF][offset];
        }
    }

    public int getPosCount(int pos, byte b) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        } else {
            b = toUpperCase(b);
            return posCountsTable[b & 0xFF][offset];
        }
    }

    public int getDelCount(int pos) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        }
        return del[offset];
    }


    public int getInsCount(int pos) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 0;
        }
        return ins[offset];
    }

    public int getQuality(int pos, byte b) {
        int offset = pos - start;
        if (offset < 0 || offset >= nPts) {
            if (log.isDebugEnabled()) {
                log.debug("Position out of range: " + pos + " (valid range - " + start + "-" + end);
            }
            return 32;
        } else {
            b = toUpperCase(b);
            if (qualitiesTable[b & 0xFF] != null) {
                return qualitiesTable[b & 0xFF][offset];
            } else {
                log.error("Unknown nucleotide: " + b);
                return 0;
            }
        }
    }


    protected void incrementDeletion(int pos, boolean negativeStrand) {
        int offset = pos - start;
        if (offset >= 0 && offset < del.length) {
            del[offset] = del[offset] + 1;

            if (countDeletedBasesCovered) {
                if (negativeStrand) {
                    negTotal[offset] = negTotal[offset] + 1;
                } else {
                    posTotal[offset] = posTotal[offset] + 1;
                }
            }
        }
    }

    protected void incrementInsertion(AlignmentBlock insBlock) {
        int pos = insBlock.getStart();
        int offset = pos - start;
        // Insertions are between bases.  increment count at position just before insertion
        if (offset >= 0 && offset < ins.length) {
            ins[offset] = ins[offset] + 1;
        }
    }


    protected void incBlockCounts(AlignmentBlock block, boolean isNegativeStrand) {
        int start = block.getStart();
        ByteSubarray bases = block.getBases();
        if (bases != null) {
            // Only positions inside [this.start, this.start + nPts) are counted; clamp the loop to that range
            final int iFrom = Math.max(0, this.start - start);
            final int iTo = Math.min(bases.length, this.start + nPts - start);
            for (int i = iFrom; i < iTo; i++) {
                int pos = start + i;
                byte q = block.getQuality(i);
                byte n = bases.getByte(i);
                incPositionCount(pos, n, q, isNegativeStrand);
            }
        }
    }

    protected void incPositionCount(int pos, byte b, byte q, boolean isNegativeStrand) {

        int offset = pos - start;
        if (offset >= 0 && offset < nPts) {
            b = toUpperCase(b);
            int idx = b & 0xFF;
            int[] pc = posCountsTable[idx];
            int[] nc = negCountsTable[idx];
            int[] qc = qualitiesTable[idx];
            if (pc == null) {
                nucleotides.add(b);
                pc = new int[nPts];
                nc = new int[nPts];
                qc = new int[nPts];
                posCounts.put(b, pc);
                negCounts.put(b, nc);
                qualities.put(b, qc);
                posCountsTable[idx] = pc;
                negCountsTable[idx] = nc;
                qualitiesTable[idx] = qc;
            }
            if (isNegativeStrand) {
                nc[offset]++;
                negTotal[offset]++;
            } else {
                pc[offset]++;
                posTotal[offset]++;
            }
            qc[offset] += q;

            totalQ[offset] += q;

            int tmp = posTotal[offset] + negTotal[offset];
            int maxCountInt = offset / MAX_COUNT_INTERVAL;
            if (tmp > maxCounts[maxCountInt]) {
                maxCounts[maxCountInt] = tmp;
            }
        }
    }

    private static byte toUpperCase(byte b) {
        if (b >= 'a' && b <= 'z') {
            return (byte) (b - ('a' - 'A'));
        }
        return b;
    }
}


