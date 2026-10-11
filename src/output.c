#include "output.h"
#include "utils.h"
#include <math.h>

/* rescale each continuous character (column) across tips;
   other values of 'scale' leave the data unscaled:
   scale = 1: (x - min) / (max - min), so values lie in [0,1];
   scale = 2: (x - mean) / sd, with the sample standard deviation (n-1);
   a constant column (zero range or sd) is set to 0 */
static void scaleContChars(pPhyTree tree, int scale) {
    int i, j;
    double lo, hi, mean, sd, shift, divisor;

    if (scale != 1 && scale != 2)  return;

    int n = tree->ntips;
    for (j = 0; j < tree->ncont; j++) {
        lo = hi = mean = tree->tips[0]->char_c[j];
        for (i = 1; i < n; i++) {
            double x = tree->tips[i]->char_c[j];
            if (x < lo)  lo = x;
            if (x > hi)  hi = x;
            mean += x;
        }
        mean /= n;
        if (scale == 1) {
            shift = lo;
            divisor = hi - lo;
        } else {
            for (sd = 0.0, i = 0; i < n; i++)
                sd += (tree->tips[i]->char_c[j] - mean) * (tree->tips[i]->char_c[j] - mean);
            shift = mean;
            divisor = sqrt(sd / (n - 1));
        }
        for (i = 0; i < n; i++)
            tree->tips[i]->char_c[j] = (divisor > 0.0) ?
                (tree->tips[i]->char_c[j] - shift) / divisor : 0.0;
    }
}

/* NEXUS file for MrBayes */
void writeMrBayesCmd(FILE* fp, pPhyTree tree, double p_mis_c, double p_mis_d, int scale) {
    int i, j;

    scaleContChars(tree, scale);

    fprintf(fp, "#NEXUS\n");
    fprintf(fp, "Begin data;\n");
    fprintf(fp, "  dimensions ntax=%d nchar=%d;\n", tree->ntips,
            tree->ncont + tree->ndisc);
    if (tree->ncont > 0 && tree->ndisc > 0) {
        fprintf(fp, "  format datatype=mixed(continuous:1-%d,standard:%d-%d)",
                tree->ncont, tree->ncont +1, tree->ncont+tree->ndisc);
        fprintf(fp, " interleave=yes gap=- missing=?;\n");
    }
    else if (tree->ncont > 0)
        fprintf(fp, "  format datatype=continuous gap=- missing=?;\n");
    else
        fprintf(fp, "  format datatype=standard gap=- missing=?;\n");

    fprintf(fp, "  matrix\n");
    if (tree->ncont > 0) {
        for (i = 0; i < tree->ntips; i++) {
            fprintf(fp, "  %s\t", tree->tips[i]->name);
            if (tree->tips[i]->age > 1E-8) {
                for (j = 0; j < tree->ncont; j++) {
                    if (rndu() < p_mis_c)
                        fprintf(fp, "  ?   \t");
                    else if (tree->tips[i]->char_c[j] < 0.0)
                        fprintf(fp, "%.4lf\t", tree->tips[i]->char_c[j]);
                    else
                        fprintf(fp, " %.4lf\t", tree->tips[i]->char_c[j]);
                }
            }
            else {  // extant taxa
                for (j = 0; j < tree->ncont; j++) {
                    if (rndu() < p_mis_c/5.0)  // less missing states
                        fprintf(fp, "  ?   \t");
                    else if (tree->tips[i]->char_c[j] < 0.0)
                        fprintf(fp, "%.4lf\t", tree->tips[i]->char_c[j]);
                    else
                        fprintf(fp, " %.4lf\t", tree->tips[i]->char_c[j]);
                }
            }
            fprintf(fp, "\n");
        }
    }
    if (tree->ndisc > 0) {
        if (tree->ncont > 0)
            fprintf(fp, "\n");
        for (i = 0; i < tree->ntips; i++) {
            fprintf(fp, "  %s\t", tree->tips[i]->name);
            if (tree->tips[i]->age > 1E-8) {
                for (j = 0; j < tree->ndisc; j++) {
                    if (rndu() < p_mis_d)
                        fprintf(fp, "?");
                    else
                        fprintf(fp, "%d", tree->tips[i]->char_d[j]);
                }
            }
            else {  // extant taxa
                for (j = 0; j < tree->ndisc; j++) {
                    if (rndu() < p_mis_d/5.0)  // less missing states
                        fprintf(fp, "?");
                    else
                        fprintf(fp, "%d", tree->tips[i]->char_d[j]);
                }
            }
            fprintf(fp, "\n");
        }
    }

    fprintf(fp, "  ;\nEnd;\n\n");

    // fprintf(fp, "[\n");  // comment out the following block if needed
    fprintf(fp, "Begin trees;\n");
    fprintf(fp, "  tree myrooted=[&R]");
    writeRootedTree(fp, tree->root);
    fprintf(fp, ";\n");
    fprintf(fp, "  tree unrooted=[&U]");
    writeUnrootedTree(fp, tree->root);
    fprintf(fp, ";\nEnd;\n\n");
    
    fprintf(fp, "Begin MrBayes;\n");
    for (i = 0; i < tree->ntips; i++) {
        if (tree->tips[i]->age > 1E-8) {
            fprintf(fp, "  calibrate %s=fixed(%lf);\n", tree->tips[i]->name, tree->tips[i]->age);
        }
    }
    // fprintf(fp, "  prset nodeagepr=calibrated;\n");
    fprintf(fp, "End;\n");
    // fprintf(fp, "]\n");  // end of comment block
}
