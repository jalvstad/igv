package org.igv.feature.genome.fasta;

import org.igv.feature.Chromosome;
import org.igv.logging.*;
import org.igv.Globals;
import org.igv.util.ParsingUtils;

import java.io.BufferedReader;
import java.io.IOException;
import java.util.*;

/**
 * Representation of a fasta (.fai) index.  This is a modified version of a similar class in Picard, but extended
 * to handle loading by URLs.
 *
 * @auther jrobinso
 * @since 2011 Aug 7
 */
public class FastaIndex {

    static Logger log = LogManager.getLogger(FastaIndex.class);

    /**
     * Store the entries.  Use a LinkedHashMap for consistent iteration in insertion order.
     */
    private final LinkedHashMap<String, FastaSequenceIndexEntry> sequenceEntries = new LinkedHashMap<String, FastaSequenceIndexEntry>();

    public FastaIndex(String indexPath) throws IOException {
        parseIndexFile(indexPath);
    }

    public Set<String> getSequenceNames() {
        return sequenceEntries.keySet();
    }

    public FastaSequenceIndexEntry getIndexEntry(String name) {
        return sequenceEntries.get(name);
    }

    public int getSequenceSize(String name) {
        FastaSequenceIndexEntry entry = sequenceEntries.get(name);
        return entry == null ? -1 : (int) entry.getSize();
    }

    /**
     * Parse the contents of an index file
     * <p/>
     * Example index file
     * <p/>
     * sequenceName size locationInFile basesPerLine bytesPerLine
     * chr01p	6220112	8	50	51
     * chr02q	8059593	6344531	50	51
     * chr03q	5803340	14565324	50	51
     *
     * @param indexFile File to parse.
     * @throws java.io.FileNotFoundException Thrown if file could not be opened.
     */
    private static String trimAtWhitespace(String s, int start, int end) {
        for (int i = start; i < end; i++) {
            if (s.charAt(i) <= ' ') {
                return s.substring(start, i);
            }
        }
        return (start == 0 && end == s.length()) ? s : s.substring(start, end);
    }

    private void parseIndexFile(String indexFile) throws IOException {

        BufferedReader reader = null;
        try {
            reader = ParsingUtils.openBufferedReader(indexFile);

            String nextLine;
            while ((nextLine = reader.readLine()) != null) {

                // Tokenize and validate the index line.
                String contig;
                long size;
                long location;
                int basesPerLine;
                int bytesPerLine;
                int t0 = nextLine.indexOf('\t');
                int t1 = t0 >= 0 ? nextLine.indexOf('\t', t0 + 1) : -1;
                int t2 = t1 >= 0 ? nextLine.indexOf('\t', t1 + 1) : -1;
                int t3 = t2 >= 0 ? nextLine.indexOf('\t', t2 + 1) : -1;
                int t4 = t3 >= 0 ? nextLine.indexOf('\t', t3 + 1) : -1;
                if (t3 >= 0 && t4 < 0 && nextLine.indexOf(' ', t0 + 1) < 0) {
                    contig = trimAtWhitespace(nextLine, 0, t0);
                    size = Long.parseLong(nextLine, t0 + 1, t1, 10);
                    location = Long.parseLong(nextLine, t1 + 1, t2, 10);
                    basesPerLine = Integer.parseInt(nextLine, t2 + 1, t3, 10);
                    bytesPerLine = Integer.parseInt(nextLine, t3 + 1, nextLine.length(), 10);
                } else {
                    String[] tokens = Globals.singleTabMultiSpacePattern.split(nextLine);
                    int nTokens = tokens.length;
                    if (nTokens != 5) {
                        log.warn("Skipping fasta index line: " + nextLine);
                        continue;
                    }
                    // Parse the index line.
                    contig = trimAtWhitespace(tokens[0], 0, tokens[0].length());
                    size = Long.parseLong(tokens[1]);
                    location = Long.parseLong(tokens[2]);
                    basesPerLine = Integer.parseInt(tokens[3]);
                    bytesPerLine = Integer.parseInt(tokens[4]);
                }

                // Build sequence structure
                add(new FastaSequenceIndexEntry(contig, location, size, basesPerLine, bytesPerLine));
            }
            if(sequenceEntries.size() == 0) {
                throw new RuntimeException("No sequences found in " + indexFile);
            }
        } finally {
            if (reader != null) {
                reader.close();
            }
        }
    }

    private void add(FastaSequenceIndexEntry indexEntry) {
        final FastaSequenceIndexEntry ret = sequenceEntries.put(indexEntry.getContig(), indexEntry);
        if (ret != null) {
            throw new RuntimeException("Contig '" + indexEntry.getContig() + "' already exists in fasta index.");
        }
    }


    /**
     * Hold an individual entry in a fasta sequence index file.
     */
    public static class FastaSequenceIndexEntry {
        private String contig;
        private long position;
        private long size;
        private int basesPerLine;
        private int bytesPerLine;


        /**
         * Create a new entry with the given parameters.
         *
         * @param contig       Contig this entry represents.
         * @param position     Location (byte coordinate) in the fasta file.
         * @param size         The number of bases in the contig.
         * @param basesPerLine How many bases are on each line.
         * @param bytesPerLine How many bytes are on each line (includes newline characters).
         */
        public FastaSequenceIndexEntry(String contig,
                                       long position,
                                       long size,
                                       int basesPerLine,
                                       int bytesPerLine) {
            this.contig = contig;
            this.position = position;
            this.size = size;
            this.basesPerLine = basesPerLine;
            this.bytesPerLine = bytesPerLine;
        }

        /**
         * @return The contig.
         */
        public String getContig() {
            return contig;
        }

        /**
         * @return seek position within the fasta, in bytes
         */
        public long getPosition() {
            return position;
        }

        /**
         * @return size of the contig bases, in bytes.
         */
        public long getSize() {
            return size;
        }

        /**
         * @return Number of bases in a given fasta line
         */
        public int getBasesPerLine() {
            return basesPerLine;
        }

        /**
         * @return Number of bytes (bases + whitespace) in a line.
         */
        public int getBytesPerLine() {
            return bytesPerLine;
        }


        /**
         * @return A string representation of the contig line.
         */
        public String toString() {
            return String.format("contig %s; position %d; size %d; basesPerLine %d; bytesPerLine %d", contig,
                    position,
                    size,
                    basesPerLine,
                    bytesPerLine);
        }
    }

    /**
     * Chromosome objects {name, length} can be defined from the fasta index.
     * @return
     */
    public List<Chromosome> getChromosomes() {
        int i = 0;
        List<Chromosome> chromosomes = new ArrayList<>();
        for(Map.Entry<String, FastaSequenceIndexEntry> e : sequenceEntries.entrySet()) {
            int length = e.getValue() == null ? -1 : (int) e.getValue().getSize();
            chromosomes.add(new Chromosome(i++, e.getKey(), length));
        }
        return chromosomes;
    }
}
