package org.igv.util;

/**
 * Created by IntelliJ IDEA.
 * User: jesse
 * Date: Jan 19, 2010
 * Time: 5:30:36 PM
 * To change this template use File | Settings | File Templates.
 */

import org.igv.exceptions.DataLoadException;

import java.io.File;
import java.io.FileInputStream;
import java.io.InputStream;
import java.security.MessageDigest;

import java.util.HexFormat;

public class MD5Checksum {

    private static final HexFormat HEX = HexFormat.of();
    private static final ThreadLocal<byte[]> READ_BUF = ThreadLocal.withInitial(() -> new byte[16384]);

    private static byte[] createChecksum(String filename) throws
            Exception {
        try (InputStream fis = new FileInputStream(filename)) {
            byte[] buffer = READ_BUF.get();
            MessageDigest complete = MessageDigest.getInstance("MD5");
            int numRead;
            while ((numRead = fis.read(buffer)) != -1) {
                if (numRead > 0) {
                    complete.update(buffer, 0, numRead);
                }
            }
            return complete.digest();
        }
    }

    public static String getMD5Checksum(String filename) throws Exception {
        File fileName = new File(filename);

        //TODO Make a better output file naming convention.
        if (fileName.isFile()) {
            byte[] b = createChecksum(filename);
            return HEX.formatHex(b);
        }
        throw new DataLoadException("No file found", filename);
    }
}
