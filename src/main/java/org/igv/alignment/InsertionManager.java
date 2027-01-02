package org.igv.alignment;

import org.igv.feature.genome.Genome;
import org.igv.feature.genome.GenomeManager;

import java.util.*;
import java.util.concurrent.ConcurrentHashMap;

/**
 * Created by jrobinso on 12/22/16.
 * <p>
 * Experimental class to test strategies for drawing insertions
 */
public class InsertionManager {

    private static InsertionManager theInstance = new InsertionManager();

    private Map<String, Map<Integer, InsertionMarker>> insertionMaps;
    private Map<String, Integer> selectedInsertions;

    InsertionMarker selectedInsertion;

    public static InsertionManager getInstance() {
        return theInstance;
    }

    private InsertionManager() {
        this.insertionMaps = new ConcurrentHashMap<>(100);
        this.selectedInsertions = new ConcurrentHashMap<>(100);
    }

    public void clear() {
        this.insertionMaps.clear();
        this.selectedInsertions.clear();
        this.selectedInsertion = null;
    }

    public List<InsertionMarker> getInsertions(String chrName, double start, double end) {
        if (chrName == null) return null;

        Map<Integer, InsertionMarker> insertionMap = insertionMaps.get(chrName);
        if (insertionMap == null) return null;

        // Avoid Stream/Collectors overhead on every RulerPanel repaint
        List<InsertionMarker> result = new ArrayList<>();
        for (InsertionMarker im : insertionMap.values()) {
            if (im.position + im.size >= start && im.position <= end) {
                result.add(im);
            }
        }
        return result;
    }

    public void setSelected(InsertionMarker insertionMarker) {
        this.selectedInsertion = insertionMarker;
    }

    public synchronized void processAlignments(String chr, List<Alignment> alignments) {

        // Defer chromosome lookup and map creation until an alignment actually has insertions
        Map<Integer, InsertionMarker> insertionMap = null;
        for (Alignment a : alignments) {
            AlignmentBlock[] blocks = a.getInsertions();
            if (blocks != null && blocks.length > 0) {
                if (insertionMap == null) {
                    Genome genome = GenomeManager.getInstance().getCurrentGenome();
                    chr = genome == null ? chr : genome.getCanonicalChrName(chr);
                    if (chr == null) return;
                    insertionMap = insertionMaps.computeIfAbsent(chr, k -> new ConcurrentHashMap<>());
                }
                for (AlignmentBlock block : blocks) {
                    int start = block.getStart();
                    int length = block.getLength();
                    InsertionMarker insertionMarker = insertionMap.get(start);
                    if (insertionMarker == null) {
                        insertionMap.put(start, new InsertionMarker(start, length));
                    } else if (length > insertionMarker.size) {
                        insertionMarker.size = length;
                    }
                }
            }
        }
    }

}
