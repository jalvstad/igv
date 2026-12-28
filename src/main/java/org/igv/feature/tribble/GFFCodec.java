package org.igv.feature.tribble;

import org.igv.logging.*;
import org.igv.Globals;
import org.igv.exceptions.ParserException;
import org.igv.feature.BasicFeature;
import org.igv.feature.SequenceOntology;
import org.igv.feature.Strand;
import org.igv.feature.genome.Genome;
import org.igv.track.TrackProperties;
import org.igv.ui.IGV;
import org.igv.ui.color.ColorUtilities;
import org.igv.feature.FormatUtils;
import org.igv.util.ParsingUtils;
import org.igv.util.StringUtils;
import org.igv.util.collections.CI;
import htsjdk.tribble.AsciiFeatureCodec;
import htsjdk.tribble.Feature;
import htsjdk.tribble.exception.CodecLineParsingException;
import htsjdk.tribble.readers.LineIterator;

import java.util.*;

/**
 * Notes from GFF3 spec  http://www.sequenceontology.org/gff3.shtml
 * These tags have predefined meanings (tags are case sensitive):
 * <p/>
 * ID	   Indicates the name of the feature (unique).
 * Name   Display name for the feature.
 * Alias  A secondary name for the feature.
 * Parent Indicates the parent of the feature.
 * <p/>
 * Specs:
 * GFF3  http://www.sequenceontology.org/gff3.shtml
 * GFF2 specification: http://www.sanger.ac.uk/resources/software/gff/spec.html
 * UCSC GFF (GFF "1") http://genome.ucsc.edu/FAQ/FAQformat#format3
 * GTF  http://mblab.wustl.edu/GTF2.html
 * UCSC GTF  http://genome.ucsc.edu/FAQ/FAQformat#format4
 * Feature type definitions http://www.ebi.ac.uk/embl/Documentation/FT_definitions/feature_table.html#7.2
 */
public class GFFCodec extends AsciiFeatureCodec<Feature> {

    private static Logger log = LogManager.getLogger(GFFCodec.class);


    private static final String[] COLOR_NAMES = new String[]{"color", "Color", "colour", "Colour"};

    HashSet<String> ignoredTypes = new HashSet();
    private TrackProperties trackProperties = null;
    private CI.CIHashSet featuresToHide = new CI.CIHashSet();
    private FeatureFileHeader header;
    private Helper helper;
    private Genome genome;
    private boolean fastaSection = false;
    private Version version;
    boolean gencode = false;

    public enum Version {
        GFF2, GFF3, GTF;
    }

    public GFFCodec(Genome genome, String [] filterTypes) {
        super(Feature.class);
        // Assume GFF2 until shown otherwise.  This might get overriden during reading.
        helper = new GFF2Helper();
        this.genome = genome;
        if(filterTypes != null) {
            this.ignoredTypes.addAll (Arrays.asList(filterTypes));
        }
    }

    public GFFCodec(Version version, Genome genome, String[] filterTypes) {
        super(Feature.class);
        this.genome = genome;
        this.version = version;
        if(filterTypes != null) {
            this.ignoredTypes.addAll (Arrays.asList(filterTypes));
        }
        if (version == Version.GFF3) {
            helper = new GFF3Helper();
        } else {
            helper = new GFF2Helper();
        }
    }

    public Version getVersion() {
        return version;
    }

    public void readHeaderLine(String line) {
        if (header == null) {
            header = new FeatureFileHeader();
        }
        if (line.startsWith("#track") || line.startsWith("##track")) {
            trackProperties = new TrackProperties();
            ParsingUtils.parseTrackLine(line, trackProperties);
            header.setTrackProperties(trackProperties);
        } else if (line.startsWith("##gff-version") && line.contains("3")) {
            String[] tokens = Globals.whitespacePattern.split(line);
            if (tokens.length > 1 && tokens[1].startsWith("3")) {
                version = Version.GFF3;
                helper = new GFF3Helper();
            }
        } else if (line.startsWith("##provider") && line.contains("GENCODE")) {
            gencode = true;
        } else if (line.startsWith("#nodecode") || line.startsWith("##nodecode")) {
            helper.setUrlDecoding(false);
        } else if (line.startsWith("#hide") || line.startsWith("##hide")) {
            String[] kv = line.split("=");
            if (kv.length > 1) {
                featuresToHide.addAll(Arrays.asList(kv[1].split(",")));
            }
        } else if (line.startsWith("#displayName") || line.startsWith("##displayName")) {
            String[] nameTokens = line.split("=");
            if (nameTokens.length < 2) {
                helper.setNameFields(null);
            } else {
                String[] fields = nameTokens[1].split(",");
                helper.setNameFields(fields);
            }
        }
    }

    public Object readActualHeader(LineIterator reader) {

        if (header == null) {
            header = new FeatureFileHeader();
        }
        String line;
        int nLines = 0;
        try {
            while (reader.hasNext()) {
                line = reader.peek();
                if (line.startsWith("#")) {
                    nLines++;
                    readHeaderLine(line);
                    reader.next();
                } else {
                    break;
                }
            }

            header.setTrackProperties(trackProperties);
            return header;
        } catch (Exception e) {
            throw new CodecLineParsingException("Error parsing header: " + e.getMessage(), e);
        }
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
        String pathLowerCase = path.toLowerCase();
        if (pathLowerCase.endsWith(".gz")) pathLowerCase = pathLowerCase.substring(0, pathLowerCase.length() - 3);
        return pathLowerCase.endsWith(".gff") || pathLowerCase.endsWith(".gff3") ||
                pathLowerCase.endsWith(".gvf") || pathLowerCase.endsWith(".gtf");
    }

    private static int parseCoord(String line, int begin, int end) {
        try {
            return Integer.parseInt(line, begin, end, 10);
        } catch (NumberFormatException e) {
            return (int) Double.parseDouble(line.substring(begin, end));
        }
    }

    public BasicFeature decode(String line) {

        if (fastaSection) {
            return null;
        }
        if (line.startsWith("#")) {
            if (line.toUpperCase().startsWith("##FASTA")) {
                fastaSection = true;
            }
            return null;
        }

        int t0 = line.indexOf('\t');
        if (t0 < 0) return null;
        int t1 = line.indexOf('\t', t0 + 1);
        if (t1 < 0) return null;
        int t2 = line.indexOf('\t', t1 + 1);
        if (t2 < 0) return null;
        int t3 = line.indexOf('\t', t2 + 1);
        if (t3 < 0) return null;
        int t4 = line.indexOf('\t', t3 + 1);
        if (t4 < 0) return null;
        int t5 = line.indexOf('\t', t4 + 1);
        if (t5 < 0) return null;
        int t6 = line.indexOf('\t', t5 + 1);
        if (t6 < 0) return null;
        int t7 = line.indexOf('\t', t6 + 1);
        if (t7 < 0) return null;
        int lastTab = line.indexOf('\t', t7 + 1);

        String chrToken = line.substring(0, t0).trim();
        String featureType = line.substring(t1 + 1, t2).trim();

        if (!ignoredTypes.isEmpty() && ignoredTypes.contains(featureType)) {
            return null;
        }

        String chromosome = genome == null ? chrToken : genome.getCanonicalChrName(chrToken);

        // GFF coordinates are 1-based inclusive (length = end - start + 1)
        // IGV (UCSC) coordinates are 0-based exclusive.  Adjust start and end accordingly
        int start;
        int end;
        int col = 3;
        try {
            start = parseCoord(line, t2 + 1, t3) - 1;
            if (start < 0) throw new ParserException("Start index must be 1 or larger; GFF is 1-based", -1, line);
            col++;
            end = parseCoord(line, t3 + 1, t4);
        } catch (NumberFormatException ne) {
            String msg = String.format("Column %d must contain a numeric value. %s", col + 1, ne.getMessage());
            throw new ParserException(msg, -1, line);
        }
        Strand strand = Strand.NONE;
        if (t6 - t5 == 2) {
            char sc = line.charAt(t5 + 1);
            if (sc == '-') {
                strand = Strand.NEGATIVE;
            } else if (sc == '+') {
                strand = Strand.POSITIVE;
            }
        }

        String attributeString = lastTab >= 0 ? line.substring(t7 + 1, lastTab) : line.substring(t7 + 1);

        Map<String, String> attributes = new LinkedHashMap<>(8);

        helper.parseAttributes(attributeString, attributes);

        String id = helper.getID(attributes, featureType);
        String[] parentIds = helper.getParentIds(attributes, attributeString);

        BasicFeature f = new BasicFeature(chromosome, start, end, strand);


        // Set "thick start/end" => corresponds to coding start & end, for UTRs
        if (SequenceOntology.utrTypes.contains(featureType)) {
            boolean plus = (SequenceOntology.fivePrimeUTRTypes.contains(featureType) && strand == Strand.POSITIVE) ||
                    (SequenceOntology.threePrimeUTRTypes.contains(featureType) && strand == Strand.NEGATIVE);
            if (plus) {
                f.setThickStart(end);
            } else {
                f.setThickEnd(end);
            }
        }

        // Column 8 is phase for gff3 and gtf.  Column is ambiguous for the deprecated GFF2 format,
        // so translation is not supported.
        String phaseString = line.substring(t6 + 1, t7).trim();
        if (!phaseString.equals(".") && version != Version.GFF2) {
            int phaseOrFrame = Integer.parseInt(phaseString);
            int frame = (3 - phaseOrFrame) % 3;
            f.setReadingFrame(frame);
        }

        f.setName(helper.getName(attributes));
        f.setType(featureType);

        id = id != null ? id : "igv_" + UUID.randomUUID().toString();
        f.setIdentifier(id);

        f.setParentIds(parentIds);
        f.setAttributes(attributes);

        for (String colorName : COLOR_NAMES) {
            String colorValue = attributes.get(colorName);
            if (colorValue != null) {
                f.setColor(ColorUtilities.stringToColor(colorValue));
                break;
            }
        }

        if (!featuresToHide.isEmpty() && featuresToHide.contains(featureType)) {
            if (IGV.hasInstance()) genome.getFeatureDB().addFeature(f);
            return null;
        }

        return f;

    }

    public Object getHeader() {
        return header;
    }

    private Strand convertStrand(String strandString) {
        Strand strand = Strand.NONE;
        if (strandString.equals("-")) {
            strand = Strand.NEGATIVE;
        } else if (strandString.equals("+")) {
            strand = Strand.POSITIVE;
        }

        return strand;
    }

    static StringBuffer buf = new StringBuffer();

    static String getDescription(Map<String, String> attributes, String type) {
        buf.setLength(0);
        buf.append(type);
        buf.append("<br>");
        FormatUtils.printAttributes(attributes, buf, 100);
        return buf.toString();
    }


    public interface Helper {

        String[] getParentIds(Map<String, String> attributes, String attributeString);

        void parseAttributes(String attributeString, Map<String, String> map);

        String getID(Map<String, String> attributes, String type);

        void setUrlDecoding(boolean b);

        String getName(Map<String, String> attributes);

        void setNameFields(String[] fields);

    }

    public static class GFF2Helper implements Helper {

        static String[] DEFAULT_NAME_FIELDS = {"alias", "gene", "ID", "Locus", "locus", "Name", "name", "gene_name",
                "primary_name", "systematic_id", "transcript_id", "gene_id"};
        static List<String> idFields = new ArrayList<String>(Arrays.asList(DEFAULT_NAME_FIELDS));

        static {
            idFields.add("transcript_id");
        }

        static String[] possParentNames = new String[]{"transcript_id", "id", "mRNA", "systematic_id", "gene", "transcriptId", "Parent", "proteinId"};

        private String[] nameFields;

        GFF2Helper() {
            this(DEFAULT_NAME_FIELDS);
        }

        GFF2Helper(String[] nameFields) {
            if (nameFields != null) {
                this.nameFields = nameFields;
            }

        }

        public void setUrlDecoding(boolean b) {
            // Ignored,  GFF2 files are never url DECODED
        }


        public void parseAttributes(String description, Map<String, String> kvalues) {

            int len = description.length();
            int start = 0;
            while (start < len && description.charAt(start) <= ' ') start++;
            int end = len;
            while (end > start && description.charAt(end - 1) <= ' ') end--;

            int pos = start;
            while (pos < end) {
                boolean inQuotes = false;
                int pairEnd = pos;
                while (pairEnd < end) {
                    char c = description.charAt(pairEnd);
                    if (c == '"') {
                        inQuotes = !inQuotes;
                    } else if (c == ';' && !inQuotes) {
                        break;
                    }
                    pairEnd++;
                }

                // Trim leading whitespace of pair (matching breakQuotedString behavior for non-empty tokens)
                int pStart = pos;
                int pEnd = pairEnd;
                while (pStart < pEnd && description.charAt(pStart) <= ' ') pStart++;
                while (pEnd > pStart && description.charAt(pEnd - 1) <= ' ') pEnd--;

                if (pEnd > pStart) {
                    char delim = ' ';
                    int sep = description.indexOf(delim, pStart);
                    if (sep < 0 || sep >= pEnd - 1) {
                        int eq = description.indexOf('=', pStart);
                        if (eq >= 0 && eq < pEnd - 1) {
                            delim = '=';
                            sep = eq;
                        } else {
                            pos = pairEnd + 1;
                            continue;
                        }
                    }
                    int nextSep = description.indexOf(delim, sep + 1);
                    int valEnd = (nextSep >= 0 && nextSep < pEnd) ? nextSep : pEnd;

                    int kStart = pStart;
                    int kEnd = sep;
                    while (kStart < kEnd && description.charAt(kStart) <= ' ') kStart++;
                    while (kEnd > kStart && description.charAt(kEnd - 1) <= ' ') kEnd--;

                    int vStart = sep + 1;
                    int vEnd = valEnd;
                    while (vStart < vEnd && description.charAt(vStart) <= ' ') vStart++;
                    while (vEnd > vStart && description.charAt(vEnd - 1) <= ' ') vEnd--;

                    String rawKey = description.substring(kStart, kEnd);
                    String rawVal = description.substring(vStart, vEnd);
                    kvalues.put(stripQuotes(rawKey), stripQuotes(rawVal));
                }
                pos = pairEnd + 1;
            }
        }

        private static String stripQuotes(String s) {
            int first = s.indexOf('"');
            if (first < 0) {
                return s;
            }
            int last = s.length() - 1;
            if (first == 0 && last > 0 && s.charAt(last) == '"' && s.indexOf('"', 1) == last) {
                return s.substring(1, last);
            }
            return s.replace("\"", "");
        }

        /**
         * @param attributes
         * @param attributeString
         * @return
         */

        private static String trimIfNeeded(String s) {
            int len = s.length();
            if (len == 0 || (s.charAt(0) > ' ' && s.charAt(len - 1) > ' ')) {
                return s;
            }
            return s.trim();
        }

        public String[] getParentIds(Map<String, String> attributes, String attributeString) {

            if (!attributes.isEmpty()) {
                for (String possName : possParentNames) {
                    String parentVal = attributes.get(possName);
                    if (parentVal != null) {
                        String parent = trimIfNeeded(parentVal);
                        if (!parent.isEmpty()) {
                            return new String[]{parent};
                        }
                    }
                }
            }
            return null;
        }

        private final Map<String, String> typeIdKeyCache = new HashMap<>();

        public String getID(Map<String, String> attributes, String type) {

            //Search for an attribute == type,  take this as ID
            String id = attributes.get(type);
            if (id != null && !id.isEmpty()) {
                return id;
            }

            // Try <type>_id convention
            String typeIdKey = typeIdKeyCache.computeIfAbsent(type, t -> t + "_id");
            id = attributes.get(typeIdKey);
            if (id != null && !id.isEmpty()) {
                return id;
            }


            for (String nf : idFields) {
                String val = attributes.get(nf);
                if (val != null) {
                    String tmp = trimIfNeeded(val);
                    if (!tmp.isEmpty()) return tmp;
                }
            }

            String name = getName(attributes);
            if (name != null) {
                String tmp = trimIfNeeded(name);
                if (!tmp.isEmpty()) {
                    return tmp;
                }
            }

            return null;
        }

        public String getName(Map<String, String> attributes) {

            if (attributes.size() > 0 && nameFields != null) {
                for (String nf : nameFields) {
                    String val = attributes.get(nf);
                    if (val != null) {
                        return val;
                    }
                }
            }

            return null;
        }

        public void setNameFields(String[] nameFields) {
            this.nameFields = nameFields;
        }

    }

    public static class GFF3Helper implements Helper {

        static String[] DEFAULT_NAME_FIELDS = {"Name", "Alias", "ID", "gene", "locus", "gene_name"};
        private boolean useUrlDecoding = true;

        private String[] nameFields;

        public GFF3Helper() {
            this(DEFAULT_NAME_FIELDS);
        }

        GFF3Helper(String[] nameFields) {
            if (nameFields != null) {
                this.nameFields = nameFields;
            }

        }


        public String[] getParentIds(Map<String, String> attributes, String ignored) {
            String parentIdString = attributes.get("Parent");
            if (parentIdString != null) {
                if (parentIdString.indexOf(',') < 0) {
                    return new String[]{parentIdString};
                }
                return parentIdString.split(",");
            } else {
                return null;
            }
        }

        /**
         * Parse the column 9 attributes.  Attributes are separated by semicolons.
         * <p/>
         * TODO -- quotes (column 9) are explicitly forbidden in GFF3 -- should breakQuotedString be used?
         *
         * @param description
         * @param kvalues
         */
        private static boolean needsUrlDecode(String s) {
            return s.indexOf('%') >= 0 || s.indexOf('+') >= 0;
        }

        public void parseAttributes(String description, Map<String, String> kvalues) {

            int len = description.length();
            int start = 0;
            while (start < len && description.charAt(start) <= ' ') start++;
            int end = len;
            while (end > start && description.charAt(end - 1) <= ' ') end--;

            int pos = start;
            boolean checkDecode = useUrlDecoding && needsUrlDecode(description);
            while (pos < end) {
                int semi = description.indexOf(';', pos);
                int pairEnd = (semi >= 0 && semi < end) ? semi : end;
                int eq = description.indexOf('=', pos);

                int kStart = pos;
                int kEnd = (eq >= 0 && eq < pairEnd) ? eq : pairEnd;
                while (kStart < kEnd && description.charAt(kStart) <= ' ') kStart++;
                while (kEnd > kStart && description.charAt(kEnd - 1) <= ' ') kEnd--;

                String key = description.substring(kStart, kEnd);
                String value;
                if (eq >= 0 && eq < pairEnd) {
                    int vStart = eq + 1;
                    int nextEq = description.indexOf('=', vStart);
                    int vEnd = (nextEq >= 0 && nextEq < pairEnd) ? nextEq : pairEnd;
                    while (vStart < vEnd && description.charAt(vStart) <= ' ') vStart++;
                    while (vEnd > vStart && description.charAt(vEnd - 1) <= ' ') vEnd--;
                    value = description.substring(vStart, vEnd);
                } else {
                    value = "";
                }

                if (checkDecode) {
                    if (needsUrlDecode(key)) key = StringUtils.decodeURL(key);
                    if (needsUrlDecode(value)) value = StringUtils.decodeURL(value);
                }
                kvalues.put(key, value);
                pos = pairEnd + 1;
            }
        }

        public void setUrlDecoding(boolean useUrlDecoding) {
            this.useUrlDecoding = useUrlDecoding;
        }

        public String getName(Map<String, String> attributes) {

            if (attributes.size() > 0 && nameFields != null) {
                for (String nf : nameFields) {
                    if (attributes.containsKey(nf)) {
                        return attributes.get(nf);
                    }
                }
            }

            return null;
        }

        public String getID(Map<String, String> attributes, String ignore) {
            return attributes.get("ID");
        }

        public void setNameFields(String[] nameFields) {
            this.nameFields = nameFields;
        }
    }


}
