package org.igv.feature.tribble;

import org.igv.Globals;
import org.igv.feature.BasicFeature;
import org.igv.feature.Exon;
import org.igv.feature.IGVFeature;
import org.igv.feature.Strand;
import org.igv.feature.genome.Genome;

import java.util.List;

/**
 * @author Jim Robinson
 * @date 11/19/11
 */
public class UCSCGeneTableCodec extends UCSCCodec<IGVFeature> {

    private int nameColumn = 0;
    private int idColumn = 1;
    private int chrColumn = 2;
    private int strandColumn = 3;
    private int startColumn = 4;
    private int endColumn = 5;
    private int cdStartColumn = 6;
    private int cdEndColumn = 7;
    private int exonCountColumn = 8;
    private int startsBufferColumn = 9;
    private int endsBufferColumn = 10;
    private int frameBufferColumn = 15;
    private int scoreColumn = -1;

    public enum Type {

        REFFLAT, GENEPRED, UCSCGENE, GENEPRED_EXT
    }

    private Genome genome;
    private Type type;


    public UCSCGeneTableCodec(Type type, Genome genome) {
        super(BasicFeature.class);

        this.genome = genome;
        this.type = type;
        switch (type) {
            case REFFLAT:
                break;
            case UCSCGENE:
                idColumn = 0;
                chrColumn = 1;
                strandColumn = 2;
                startColumn = 3;
                endColumn = 4;
                cdStartColumn = 5;
                cdEndColumn = 6;
                exonCountColumn = 7;
                startsBufferColumn = 8;
                endsBufferColumn = 9;
                nameColumn = 10;
                break;
            case GENEPRED_EXT:
                idColumn = 0;
                chrColumn = 1;
                strandColumn = 2;
                startColumn = 3;
                endColumn = 4;
                cdStartColumn = 5;
                cdEndColumn = 6;
                exonCountColumn = 7;
                startsBufferColumn = 8;
                endsBufferColumn = 9;
                scoreColumn = 10;
                nameColumn = 11;
                frameBufferColumn = 14;
                break;
            case GENEPRED:
                nameColumn = 12;
        }

    }

    /**
     * Decode a line as a Feature.
     *
     * @param line the input line to decode
     * @return Return the Feature encoded by the line,  or null if the line does not represent a feature (e.g. is
     * a comment)
     */
    public BasicFeature decode(String line) {
        if (line.startsWith("#")) {
            //Header line
            readHeaderLine(line);
            return null;
        }

        if (line.indexOf('"') >= 0) {
            line = line.replace("\"", "");
        }
        String[] tokens = splitTab(line);
        BasicFeature gene = decode(tokens);
        gene.setRepresentation(line);
        return gene;
    }

    private static String[] splitTab(String line) {
        int len = line.length();
        int count = 1;
        for (int i = 0; i < len; i++) {
            if (line.charAt(i) == '\t') {
                count++;
            }
        }
        // Match String.split("\t") limit 0 behavior (drop trailing empty fields)
        int end = len;
        while (end > 0 && line.charAt(end - 1) == '\t') {
            end--;
            count--;
        }
        String[] tokens = new String[count];
        int start = 0;
        int idx = 0;
        for (int i = 0; i < end; i++) {
            if (line.charAt(i) == '\t') {
                tokens[idx++] = line.substring(start, i);
                start = i + 1;
            }
        }
        if (idx < count) {
            tokens[idx] = line.substring(start, end);
        }
        return tokens;
    }

    public BasicFeature decode(String[] tokens) {

        int tokenCount = tokens.length;

        if (tokenCount <= strandColumn) {
            return null;
        }

        String identifier = tokens[idColumn].trim();
        String name = null;
        if (tokenCount > nameColumn && tokens[nameColumn] != null) {
            name = tokens[nameColumn];
        }

        if (name == null || name.length() == nameColumn) {
            name = identifier;
        }

        String chrToken = tokens[chrColumn].trim();
        String chr = genome == null ? chrToken : genome.getCanonicalChrName(chrToken);

        int start = Integer.parseInt(tokens[startColumn]);
        int end = Integer.parseInt(tokens[endColumn]);
        String strandString = tokens[strandColumn];
        Strand strand = Strand.NONE;
        if (strandString != null) {
            if (strandString.trim().equals("+")) {
                strand = Strand.POSITIVE;
            } else if (strandString.trim().equals("-")) {
                strand = Strand.NEGATIVE;
            }
        }

        BasicFeature gene = new BasicFeature(chr, start, end, strand);


        gene.setName(name);
        gene.setIdentifier(identifier);

        if (tokenCount > 7) {
            gene.setThickStart(Integer.parseInt(tokens[6]));
            gene.setThickEnd(Integer.parseInt(tokens[7]));
        }

        if (scoreColumn > 0 && tokenCount > scoreColumn) {
            gene.setScore((float) Double.parseDouble(tokens[scoreColumn]));
        }

        // Coding information is optional
        if (tokenCount > 8) {
            createExons(tokens, tokenCount, gene, chr, strand);
        }

        // Optional standard name column
        if (tokenCount > 16) {
            gene.setAttribute("Standard Name", tokens[16]);
        }

        return gene;
    }

    /**
     * This function returns true iff the File potentialInput can be parsed by this
     * codec.
     * <p/>
     * There is an assumption that there's never a situation where two different Codecs
     * return true for the same file.  If this occurs, the recommendation would be to error out.
     * <p/>
     * Note this function must never throw an error.  All errors should be trapped
     * and false returned.
     *
     * @param path the file to test for parsability with this codec
     * @return true if potentialInput can be parsed, false otherwise
     */
    public boolean canDecode(String path) {
        return true;
    }


    private static int parseCommaInts(String s, int[] out) {
        int len = s.length();
        while (len > 0 && s.charAt(len - 1) == ',') {
            len--;
        }
        int count = 0;
        int pos = 0;
        while (pos <= len) {
            int comma = s.indexOf(',', pos);
            int end = (comma >= 0 && comma < len) ? comma : len;
            if (count >= out.length) {
                return -1;
            }
            out[count++] = Integer.parseInt(s, pos, end, 10);
            if (end == len) {
                break;
            }
            pos = comma + 1;
        }
        return count;
    }

    private void createExons(String[] tokens, int tokenCount, BasicFeature gene, String chr,
                             Strand strand)
            throws NumberFormatException {

        int cdStart = Integer.parseInt(tokens[cdStartColumn]);
        int cdEnd = Integer.parseInt(tokens[cdEndColumn]);

        int exonCount = Integer.parseInt(tokens[exonCountColumn]);
        if (exonCount > 0) {
            int[] starts = new int[exonCount];
            int[] ends = new int[exonCount];
            int nStarts = parseCommaInts(tokens[startsBufferColumn], starts);
            int nEnds = parseCommaInts(tokens[endsBufferColumn], ends);
            if (nStarts == exonCount && nEnds == exonCount) {
                gene.initExons(exonCount);
                int exonNumber = (strand == Strand.NEGATIVE ? exonCount : 1);
                for (int i = 0; i < exonCount; i++) {
                    Exon exon = new Exon(chr, starts[i], ends[i], strand);
                    exon.setCodingStart(cdStart);
                    exon.setCodingEnd(cdEnd);
                    gene.addExon(exon);

                    exon.setNumber(exonNumber);
                    if (strand == Strand.NEGATIVE) {
                        exonNumber--;
                    } else {
                        exonNumber++;
                    }
                }
            }
        }

        List<Exon> exons = gene.getExons();

        // Walk through exons setting mRNA start position
        int start = strand == Strand.POSITIVE ? 0 : exonCount - 1;
        int end = strand == Strand.POSITIVE ? exonCount : -1;
        int increment = strand == Strand.POSITIVE ? 1 : -1;

        int mRNABase = 0;
        for (int i = start; i != end; i += increment) {
            Exon exon = exons.get(i);
            exon.setMrnaBase(mRNABase);
            mRNABase += exon.getCodingLength();
        }


        if (type == Type.GENEPRED && tokenCount > 15) {
            String[] frameBuffer = Globals.commaPattern.split(tokens[frameBufferColumn]);
            for (int i = 0; i < frameBuffer.length; i++) {
                int exonFrame = Integer.parseInt(frameBuffer[i].trim());
                if (exonFrame == -1) {
                    exons.get(i).setNonCoding(true);
                } else {
                    exons.get(i).setReadingFrame(exonFrame);
                }
            }
        }
    }

}
