package org.igv.alignment;

public class AlignmentBlockImpl implements AlignmentBlock {

    private static ByteSubarray EMPTY_ARRAY = new ByteSubarray(new byte[0], 0, 0, (byte) 0);
    private int start;
    private int offset;
    private final byte[] basesArr;
    private final byte[] qualsArr;
    private ByteSubarray bases;
    private int basesLength = -1;
    public ByteSubarray qualities;
    private boolean softClipped = false;
    private int pixelStart;
    private int pixelEnd;
    private int padding = 0;
    private char cigarOperator;
    private int indexOnRead;

    public AlignmentBlockImpl(int start, byte[] bases, byte[] qualities) {
        this(start, bases, qualities, 0, bases.length, (char) 0);
    }

    public AlignmentBlockImpl(int start, byte[] bases, byte[] qualities, int offset, int nBases, char cigarOperator) {

        this.start = start;
        this.offset = offset;
        this.basesArr = bases;
        this.qualsArr = qualities;
        this.bases = bases.length == 0 ? EMPTY_ARRAY : null;
        this.basesLength = nBases;

        // qualities are optional in a SAMRecord, we might get null or an array of zero
        this.qualities = (qualities == null || qualities.length == 0) ? EMPTY_ARRAY : null;
        this.cigarOperator = cigarOperator;

        this.indexOnRead = offset;
    }

    @Override
    public void setPixelRange(int s, int e) {
        this.pixelStart = s;
        this.pixelEnd = e;
    }

    @Override
    public boolean containsPixel(int x) {
        return x >= this.pixelStart && x <= this.pixelEnd;
    }

    @Override
    public int getPadding() {
        return padding;
    }

    @Override
    public char getCigarOperator() {
        return cigarOperator;
    }

    @Override
    public boolean contains(int position) {
        int offset = position - start;
        return offset >= 0 && offset < getLength();
    }

    @Override
    public int getBasesLength() {
        return basesLength;
    }

    @Override
    public int getBasesOffset() {
        return offset;
    }

    @Override
    public int getLength() {
        return basesLength + padding;
    }

    @Override
    public byte getBase(int offset) {
        if (basesArr.length == 0 || offset >= basesLength) {
            return 0;
        }
        if (offset < 0) {
            throw new IndexOutOfBoundsException("Index out of bounds: " + offset);
        }
        int i = this.offset + offset;
        return i < basesArr.length ? basesArr[i] : (byte) '?';
    }

    /**
     * Return AlignmentBlock bases.  May be null
     *
     * @return
     */
    @Override
    public ByteSubarray getBases() {
        if (bases == null) {
            bases = basesArr.length == 0 ? EMPTY_ARRAY : new ByteSubarray(basesArr, offset, basesLength, (byte) '?');
        }
        return bases;
    }

    @Override
    public int getStart() {
        return start;
    }

    @Override
    public boolean hasQualities() {
        return qualsArr != null && qualsArr.length > 0 && basesLength > 0;
    }

    @Override
    public byte getQuality(int offset) {
        if (qualsArr == null || qualsArr.length == 0 || offset >= basesLength) {
            return (byte) 126;
        }
        if (offset < 0) {
            throw new IndexOutOfBoundsException("Index out of bounds: " + offset);
        }
        int i = this.offset + offset;
        return i < qualsArr.length ? qualsArr[i] : (byte) 126;
    }

    @Override
    public Byte getActualQuality(int offset) {
        if (qualsArr == null || qualsArr.length == 0 || offset >= basesLength) {
            return null;
        }
        if (offset < 0) {
            throw new IndexOutOfBoundsException("Index out of bounds: " + offset);
        }
        int i = this.offset + offset;
        return i < qualsArr.length ? qualsArr[i] : (byte) 126;
    }

    @Override
    public ByteSubarray getQualities() {
        if (qualities == null) {
            qualities = (qualsArr == null || qualsArr.length == 0) ? EMPTY_ARRAY : new ByteSubarray(qualsArr, offset, basesLength, (byte) 126);
        }
        return qualities;
    }

    @Override
    public int getEnd() {
        return start + getLength();
    }

    @Override
    public boolean isSoftClip() {
        return softClipped;
    }

    public void setSoftClipped(boolean softClipped) {
        this.softClipped = softClipped;
    }


    @Override
    public String toString() {
        StringBuffer sb = new StringBuffer();
        sb.append("[block ");
        sb.append(isSoftClip() ? "softClipped " : " ");
        sb.append(getStart());
        sb.append("-");
        sb.append(getEnd());
        sb.append(" ");
        if (bases != null) {
            sb.append(bases.getString());
        }
        sb.append("]");
        return sb.toString();
    }


    /**
     * Whether this AlignmentBlock has non-null bases
     *
     * @return
     */
    @Override
    public boolean hasBases() {
        return this.bases != null && this.bases.length > 0;
    }


    public void setPadding(int padding) {
        this.padding = padding;
    }

    public int getIndexOnRead() {
        return this.indexOnRead;
    }
}
