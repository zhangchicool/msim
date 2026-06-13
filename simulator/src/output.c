#include "output.h"
#include "utils.h"

/* NEXUS file for MrBayes */
void writeMrBayesCmd(FILE* fp, pPhyTree tree, double p_mis_c, double p_mis_d) {
    int i, j;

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
}
