/*
 * TrackRenderer.java
 *
 * Created on Sep 6, 2007, 10:07:39 AM
 *
 * To change this template, choose Tools | Templates
 * and open the template in the editor.
 */
package org.igv.renderer;

import org.igv.ui.UIConstants;
import org.igv.feature.LocusScore;
import org.igv.track.RenderContext;
import org.igv.track.Track;

import java.awt.*;
import java.util.List;

/**
 * @author jrobinso
 */
public class FeatureDensityRenderer extends DataRenderer {

    public String getDisplayName() {
        return "Feature Density";
    }

    /**
     * Render the data track as a bar chart.
     */
    public void renderScores(Track track, List<LocusScore> scores, RenderContext context, Rectangle rect) {

        double origin = context.getOrigin();
        double locScale = context.getScale();

        double maxValue = track.getDataRange().getMaximum();

        double yScaleFactor = rect.getHeight() / maxValue;

        int pX = -1;
        int rectX = (int) rect.getX();
        int rectY = (int) rect.getY();
        int rectMaxX = (int) rect.getMaxX();
        int rectMaxY = (int) rect.getMaxY();
        Color nanColor = Color.LIGHT_GRAY.brighter();
        Color barColor = Color.CYAN.darker();
        boolean drewLine = false;

        Graphics2D g = context.getGraphics();
        Color lastColor = null;

        for (LocusScore score : scores) {
            pX = (int) ((score.getStart() - origin) / locScale);

            if (pX >= 0) {

                // Plot as density in counts per MB.  Assuming bin width is 1 pixel,
                // bin width in BP is locScale * 1.  So density in bp is score / locScale.
                //    TODO -- use actual bin width
                float dataY = (float) ((score.getScore() * 1000000) / locScale);

                if (Float.isNaN(dataY)) {
                    if (lastColor != nanColor) {
                        g.setColor(nanColor);
                        lastColor = nanColor;
                    }
                    g.drawLine(pX, rectY, pX, rectMaxY);

                } else {
                    if (lastColor != barColor) {
                        g.setColor(barColor);
                        lastColor = barColor;
                    }
                    double scaledY = dataY * yScaleFactor;
                    int pY = (int) Math.max(rect.getY(), (rect.getMaxY() - scaledY));
                    g.drawLine(pX, rectMaxY, pX, pY);
                }
                if (pX > rect.getMaxX()) {
                    break;
                }
                drewLine = true;
            }
        }

        if (drewLine) {
            // Draw a single dividing line along the bottom of the rect
            g.setColor(UIConstants.getTrackPanelForeground());
            g.drawLine(rectX, rectMaxY, rectMaxX, rectMaxY);
        }

    }

}


