package org.igv.feature.genome;

public class SeqUtils {
    private static final char[] COMPLEMENT = new char[128];

    static {
        for (int i = 0; i < COMPLEMENT.length; i++) {
            COMPLEMENT[i] = (char) i;
        }
        COMPLEMENT['A'] = 'T';
        COMPLEMENT['T'] = 'A';
        COMPLEMENT['U'] = 'A';
        COMPLEMENT['G'] = 'C';
        COMPLEMENT['C'] = 'G';
        COMPLEMENT['M'] = 'K';
        COMPLEMENT['R'] = 'Y';
        COMPLEMENT['Y'] = 'R';
        COMPLEMENT['K'] = 'M';
        COMPLEMENT['V'] = 'B';
        COMPLEMENT['H'] = 'D';
        COMPLEMENT['D'] = 'H';
        COMPLEMENT['B'] = 'V';

        COMPLEMENT['a'] = 't';
        COMPLEMENT['t'] = 'a';
        COMPLEMENT['u'] = 'a';
        COMPLEMENT['g'] = 'c';
        COMPLEMENT['c'] = 'g';
        COMPLEMENT['m'] = 'k';
        COMPLEMENT['r'] = 'y';
        COMPLEMENT['y'] = 'r';
        COMPLEMENT['k'] = 'm';
        COMPLEMENT['v'] = 'b';
        COMPLEMENT['h'] = 'd';
        COMPLEMENT['d'] = 'h';
        COMPLEMENT['b'] = 'v';
    }

    /**
     * Return the complement of a nucleotide or ambiguity code
     *
     * @param inputChar
     * @return
     */
    public static char complementChar(char inputChar) {
        return inputChar < 128 ? COMPLEMENT[inputChar] : inputChar;
    }
}
