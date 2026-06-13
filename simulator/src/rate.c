#include "rate.h"
#include "utils.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

void allocRates(pTreeNode p, int nc, int nd) {
    if (p == NULL) return;
    
    // allocate space for rates
    p->rate_c = (double *)calloc(nc, sizeof(double));
    p->rate_d = (double *)calloc(nd, sizeof(double));
    if (p->rate_c == NULL || p->rate_d == NULL) {
        printf("Failed to allocate rates.\n");
        exit(1);
    }

    allocRates(p->llink, nc, nd);
    allocRates(p->rlink, nc, nd);
}

/* simulate branch rates under the given clock model;
   continuous chars use 'basec' as base rate and 'rvarc' as lognormal variance;
     discrete chars use 'based' as base rate and 'rvard' as lognormal variance;
   variance is shared within each partition, independent across partitions */
void simulateRates(pPhyTree tree,
                   int nc, int pc, double basec, double rvarc,
                   int nd, int pd, double based, double rvard) {
    int  i, l, n, m;
    pTreeNode p;
    double mu, sigma, rate;

    if (nc <= 0 && nd <= 0) return;

    tree->base_c = basec;
    tree->base_d = based;
    tree->var_c  = rvarc;
    tree->var_d  = rvard;
    allocRates(tree->root, nc, nd);

    for (i = 0; i < 2 * tree->ntips - 2; i++) {
        p = (i < tree->ntips) ? tree->tips[i] : tree->ints[i - tree->ntips];

        /* continuous rates: one lognormal draw per partition */
        if (nc > 0) {
            if (rvarc > 0.0) {
                sigma = sqrt(log(rvarc + 1.0));
                mu    = -sigma * sigma / 2.0;
                m = nc / pc;
                for (n = 0; n < pc; n++) {
                    rate = rndLogNormal(mu, sigma);
                    int end = (n < pc - 1) ? (n + 1) * m : nc;
                    for (l = n * m; l < end; l++)
                        p->rate_c[l] = rate;
                }
            } else {
                for (l = 0; l < nc; l++)
                    p->rate_c[l] = 1.0;
            }
        }

        /* discrete rates: one lognormal draw per partition */
        if (nd > 0) {
            if (rvard > 0.0) {
                sigma = sqrt(log(rvard + 1.0));
                mu    = -sigma * sigma / 2.0;
                m = nd / pd;
                for (n = 0; n < pd; n++) {
                    rate = rndLogNormal(mu, sigma);
                    int end = (n < pd - 1) ? (n + 1) * m : nd;
                    for (l = n * m; l < end; l++)
                        p->rate_d[l] = rate;
                }
            } else {
                for (l = 0; l < nd; l++)
                    p->rate_d[l] = 1.0;
            }
        }
    }
}
