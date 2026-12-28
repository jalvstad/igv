package org.igv.feature.tribble;

import org.igv.Globals;
import org.igv.feature.*;
import org.igv.feature.genome.Genome;

import java.util.LinkedHashMap;
import java.util.Map;

/**
 * Codec for UCSC / ENCDOE "broad and narrow peak" files (http://genome.ucsc.edu/FAQ/FAQformat.html#format13)
 * <p/>
 * This format is used to provide called peaks of signal enrichment based on pooled, normalized (interpreted) data. It is a BED6+4 format.
 * <p/>
 * 0 chrom - Name of the chromosome (or contig, scaffold, etc.).
 * 1 chromStart - The starting position of the feature in the chromosome or scaffold. The first base in a chromosome is numbered 0.
 * 2 chromEnd - The ending position of the feature in the chromosome or scaffold. The chromEnd base is not included in the display of the feature. For example, the first 100 bases of a chromosome are defined as chromStart=0, chromEnd=100, and span the bases numbered 0-99.
 * 3 name - Name given to a region (preferably unique). Use '.' if no name is assigned.
 * 4 score - Indicates how dark the peak will be displayed in the browser (0-1000). If all scores were '0' when the data were submitted to the DCC, the DCC assigned scores 1-1000 based on signal value. Ideally the average signalValue per base spread is between 100-1000.
 * 5 strand - +/- to denote strand or orientation (whenever applicable). Use '.' if no orientation is assigned.
 * 6 signalValue - Measurement of overall (usually, average) enrichment for the region.
 * 7 pValue - Measurement of statistical significance (-log10). Use -1 if no pValue is assigned.
 * 8 qValue - Measurement of statistical significance using false discovery rate (-log10). Use -1 if no qValue is assigned.
 * 9 peak (Narrow peak only) - Point-source called for this peak; 0-based offset from chromStart. Use -1 if no point-source called.
 *
 * @author jrobinso
 * Date: 10/16/12
 * Time: 11:35 AM
 */
public class EncodePeakCodec extends UCSCCodec {

    Genome genome;

    public EncodePeakCodec() {
        this(null);
    }

    public EncodePeakCodec(Genome genome) {
        super(BasicFeature.class);
        this.genome = genome;
    }

    @Override
    public IGVFeature decode(String nextLine) {
        if (nextLine == null) return null;
        int len = nextLine.length();
        if (len == 0) return null;
        char first = nextLine.charAt(0);
        if (first <= ' ' || first == '#' || first == 't' || first == 'b' || nextLine.charAt(len - 1) <= ' ') {
            return super.decode(nextLine);
        }

        // Fast-path standard single-tab narrowPeak (10 cols) / broadPeak (9 cols)
        int t0 = nextLine.indexOf('\t');
        if (t0 <= 0) return super.decode(nextLine);
        int t1 = nextLine.indexOf('\t', t0 + 1);
        if (t1 <= t0 + 1) return super.decode(nextLine);
        int t2 = nextLine.indexOf('\t', t1 + 1);
        if (t2 <= t1 + 1) return super.decode(nextLine);
        int t3 = nextLine.indexOf('\t', t2 + 1);
        if (t3 <= t2 + 1) return super.decode(nextLine);
        int t4 = nextLine.indexOf('\t', t3 + 1);
        if (t4 <= t3 + 1) return super.decode(nextLine);
        int t5 = nextLine.indexOf('\t', t4 + 1);
        if (t5 <= t4 + 1) return super.decode(nextLine);
        int t6 = nextLine.indexOf('\t', t5 + 1);
        if (t6 <= t5 + 1) return super.decode(nextLine);
        int t7 = nextLine.indexOf('\t', t6 + 1);
        if (t7 <= t6 + 1) return super.decode(nextLine);
        int t8 = nextLine.indexOf('\t', t7 + 1);
        if (t8 == t7 + 1) return super.decode(nextLine);
        int e8 = t8 < 0 ? len : t8;
        if (t8 >= 0 && t8 + 1 < len && nextLine.indexOf('\t', t8 + 1) >= 0) {
            return super.decode(nextLine);
        }

        String c = nextLine.substring(0, t0);
        String chr = genome == null ? c : genome.getCanonicalChrName(c);
        int start = Integer.parseInt(nextLine, t0 + 1, t1, 10);
        int end = Integer.parseInt(nextLine, t1 + 1, t2, 10);
        BasicFeature feature = new BasicFeature(chr, start, end);

        feature.setName(nextLine.substring(t2 + 1, t3));
        feature.setScore(Float.parseFloat(nextLine.substring(t3 + 1, t4)));

        int strandStart = t4 + 1;
        while (strandStart < t5 && nextLine.charAt(strandStart) <= ' ') strandStart++;
        char strandChar = (strandStart < t5) ? nextLine.charAt(strandStart) : ' ';
        if (strandChar == '-') {
            feature.setStrand(Strand.NEGATIVE);
        } else if (strandChar == '+') {
            feature.setStrand(Strand.POSITIVE);
        } else {
            feature.setStrand(Strand.NONE);
        }

        Map<String, String> attributes = new LinkedHashMap<>(8);
        attributes.put("signalValue", nextLine.substring(t5 + 1, t6));
        attributes.put("pValue", nextLine.substring(t6 + 1, t7));
        attributes.put("qValue", nextLine.substring(t7 + 1, e8));
        if (t8 >= 0 && t8 + 1 < len) {
            attributes.put("peak", nextLine.substring(t8 + 1, len));
        }
        feature.setAttributes(attributes);

        return feature;
    }

    @Override
    public BasicFeature decode(String [] tokens) {

        int tokenCount = tokens.length;


        if (tokenCount < 9) {
            return null;
        }

        String c = tokens[0];
        String chr = genome == null ? c : genome.getCanonicalChrName(c);

        //BED format, and IGV, use starting element as 0.
        int start = Integer.parseInt(tokens[1]);
        int end = Integer.parseInt(tokens[2]);
        BasicFeature feature = new BasicFeature(chr, start, end);

        feature.setName(tokens[3]);
        feature.setScore(Float.parseFloat(tokens[4]));


        Strand strand;
        String strandString = tokens[5].trim();
        char strandChar = (strandString.length() == 0) ? ' ' : strandString.charAt(0);

        if (strandChar == '-') {
            strand = Strand.NEGATIVE;
        } else if (strandChar == '+') {
            strand = Strand.POSITIVE;
        } else {
            strand = Strand.NONE;
        }
        feature.setStrand(strand);

        // Store the remaining features in description string */
        Map<String, String> attributes = new LinkedHashMap<>(8);
        if (tokens.length > 6) attributes.put("signalValue", tokens[6]);
        if (tokens.length > 7) attributes.put("pValue", tokens[7]);
        if (tokens.length > 8) attributes.put("qValue", tokens[8]);
        if (tokens.length > 9) attributes.put("peak", tokens[9]);
        feature.setAttributes(attributes);

        return feature;
    }

    @Override
    public boolean canDecode(String s) {
        return s.toLowerCase().endsWith("peak");
    }
}
