#include "seqs.h"
#include "utils.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

void allocCont(pTreeNode p, int len) {
    if (p == NULL) return;
    
    // allocate space for characters
    p->char_c = (double *)calloc(len, sizeof(double));
    if (p->char_c == NULL) {
        printf("Failed to allocate characters.\n");
        exit(1);
    }

    allocCont(p->llink, len);
    allocCont(p->rlink, len);
}

void allocDisc(pTreeNode p, int len) {
    if (p == NULL) return;
    
    // allocate space for characters
    p->char_d = (int *)calloc(len, sizeof(int));
    if (p->char_d == NULL) {
        printf("Failed to allocate characters.\n");
        exit(1);
    }

    allocDisc(p->llink, len);
    allocDisc(p->rlink, len);
}

static void simContBMCorr(pTreeNode p, double base, int nchar,
                          double *R, double *V, double *L, double *z) {
    int i, j;

    if (p->alink == NULL) {
        /* root: initialise to 0 */
        for (i = 0; i < nchar; ++i)
            p->char_c[i] = 0.0;
    } else if (p->brl < 1e-8) {
        /* negligible branch: copy ancestor unchanged */
        for (i = 0; i < nchar; ++i)
            p->char_c[i] = p->alink->char_c[i];
    } else {
        double b = base * p->brl;
        for (i = 0; i < nchar; ++i)
            for (j = 0; j < nchar; ++j)
                V[i * nchar + j] = b * sqrt(p->rate_c[i]) * R[i * nchar + j] * sqrt(p->rate_c[j]);
        rndMVN(p->char_c, p->alink->char_c, V, L, z, nchar);
    }

    if (p->llink) simContBMCorr(p->llink, base, nchar, R, V, L, z);
    if (p->rlink) simContBMCorr(p->rlink, base, nchar, R, V, L, z);
}

void simulateCont(pPhyTree tree, int len, double *R) {
    /* simulate continuous characters given the tree under BM model;
       R is correlation matrix (identity when traits are independent) */
    double *V, *L, *z;

    if (len <= 0) return;

    allocCont(tree->root, len);
    tree->ncont = len;

    V = (double *)malloc(len * len * sizeof(double));
    L = (double *)malloc(len * len * sizeof(double));
    z = (double *)malloc(len       * sizeof(double));
    if (!V || !L || !z) {
        printf("Failed to allocate MVN buffers\n");
        exit(1);
    }

    simContBMCorr(tree->root, tree->base_c, len, R, V, L, z);

    free(V); free(L); free(z);
}


int isConstChar(pTreeNode* tips, int ntips, int pos) {
    int i;
    
    for (i = 1; i < ntips; i++) {
        if (tips[i]->char_d[pos] != tips[0]->char_d[pos])
            return 0;
    }
    return 1; // when constant
}

static void freqDirichlet(int k, double alpha, double *pi) {
    int i;
    double sum_g, g[k];
    
    // generate base frequencies
    if (alpha > 0) {  // from symDir(a)
        sum_g = 0.0;
        for (i = 0; i < k; i++) {
            g[i] = rndGamma(alpha, 1);
            sum_g += g[i];
        }
        for (i = 0; i < k; i++)
            pi[i] = g[i] / sum_g;
    } else {
        for (i = 0; i < k; i++)
            pi[i] = 1.0 / k;  // equal frequencies
    }
    // for (i = 0; i < k; i++) printf("%g ", pi[i]);  printf("\n");
}

/* solve the n*n linear system A*x = b (A destroyed) via Gaussian elimination
   with partial pivoting; used to find the stationary distribution of Q */
static void solveLinear(double *A, double *b, int n, double *x) {
    int i, j, k, piv;
    double f, s, t;

    for (k = 0; k < n; k++) {
        piv = k;
        for (i = k + 1; i < n; i++)
            if (fabs(A[i * n + k]) > fabs(A[piv * n + k])) piv = i;
        if (piv != k) {
            for (j = 0; j < n; j++) {
                t = A[k * n + j]; A[k * n + j] = A[piv * n + j]; A[piv * n + j] = t;
            }
            t = b[k]; b[k] = b[piv]; b[piv] = t;
        }
        for (i = k + 1; i < n; i++) {
            f = A[i * n + k] / A[k * n + k];
            for (j = k; j < n; j++)
                A[i * n + j] -= f * A[k * n + j];
            b[i] -= f * b[k];
        }
    }
    for (i = n - 1; i >= 0; i--) {
        s = b[i];
        for (j = i + 1; j < n; j++)
            s -= A[i * n + j] * x[j];
        x[i] = s / A[i * n + i];
    }
}

/* stationary distribution pi of an n*n rate matrix Q: solve pi*Q = 0, sum(pi) = 1 */
static void freqStationary(double *Q, int n, double *pi) {
    double A[100], b[10];
    int i, j;

    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            A[i * n + j] = Q[j * n + i];  // A = Q^T
    for (j = 0; j < n; j++)
        A[(n - 1) * n + j] = 1.0;  // replace last equation with sum(pi) = 1
    for (i = 0; i < n - 1; i++)
        b[i] = 0.0;
    b[n - 1] = 1.0;

    solveLinear(A, b, n, pi);
}

/* recompute the diagonal of a user-defined Q from its off-diagonal rates,
   find its stationary frequencies pi, and rescale Q to a mean rate of 'target' */
static void normalizeQ(double *Q, int n, double target, double *pi) {
    int i, j;
    double sum;

    for (i = 0; i < n; i++) {
        Q[i * n + i] = 0.0;
        for (j = 0; j < n; j++)
            if (j != i) Q[i * n + i] -= Q[i * n + j];
    }

    freqStationary(Q, n, pi);
    /* pi must be a valid distribution; Q reducible/singular can yield
       negative, zero, or non-finite entries */
    for (i = 0; i < n; i++) {
        if (!(pi[i] > 0.0) || !isfinite(pi[i])) {
            printf("Error: user-defined Q matrix does not have a unique stationary distribution "
                   "(it may be reducible)\n");
            exit(1);
        }
    }
    
    sum = 0.0;
    for (i = 0; i < n; i++)
        sum -= pi[i] * Q[i * n + i];
    if (sum <= 0.0) {
        printf("Error: user-defined Q matrix has non-positive average rate\n");
        exit(1);
    }
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            Q[i * n + j] *= target / sum;
}

static void simDiscJump(pTreeNode p, double base, int pos, int k,
                 double *pi, double *Q) {
    /* simulate characters at pos(ition) using the jump chain;
       Q is a flat k*k rate matrix, Q[i*k+j] = rate from state i to j */
    int i, j, astate;
    double u, x, t, dist, qi;

    if (p->alink == NULL) {
        /* sample root state from pi */
        u = rndu();
        for (x = pi[0], i = 0; u > x && i < k-1; i++)
            x += pi[i+1];
        p->char_d[pos] = i;
    } else {
        astate = p->alink->char_d[pos];
        dist   = p->brl * base * p->rate_d[pos];

        /* jump chain: draw exponential waiting times */
        i  = astate;
        qi = -Q[i * k + i];
        t  = rndExp(qi);
        while (t < dist) {
            /* jump to state j != i with prob Q[i][j] / qi */
            u = rndu();
            x = 0.0;
            for (j = 0; u > x && j < k; j++) {
                if (j != i)
                    x += Q[i * k + j] / qi;
            }
            i  = j - 1;  /* j is one past the chosen state */
            qi = -Q[i * k + i];
            t += rndExp(qi);
        }
        p->char_d[pos] = i;
    }

    if (p->llink) simDiscJump(p->llink, base, pos, k, pi, Q);
    if (p->rlink) simDiscJump(p->rlink, base, pos, k, pi, Q);
}

static void simDiscTrPb(pTreeNode p, double base, int pos, int k, double *pi) {
    /* simulate characters at pos(ition) using transition probabilities */
    int i, astate;
    double u, x, dist, beta, decay, trProb[k];

    if (p->alink == NULL) {
        /* sample root state from pi */
        u = rndu();
        for (x = pi[0], i = 0; u > x && i < k-1; i++)
            x += pi[i+1];
        p->char_d[pos] = i;
    } else {
        astate = p->alink->char_d[pos];
        dist   = p->brl * base * p->rate_d[pos];

        beta = 0.0;
        for (i = 0; i < k; i++)
            beta += pi[i] * pi[i];
        beta  = 1.0 / (1.0 - beta);
        decay = exp(-beta * dist);

        /* P(i→j) = pi[j]*(1-decay) + delta(i,j)*decay */
        for (i = 0; i < k; i++)
            trProb[i] = pi[i] * (1.0 - decay) + (i == astate ? decay : 0.0);

        u = rndu();
        for (x = trProb[0], i = 0; u > x && i < k-1; i++)
            x += trProb[i+1];
        p->char_d[pos] = i;
    }

    if (p->llink) simDiscTrPb(p->llink, base, pos, k, pi);
    if (p->rlink) simDiscTrPb(p->rlink, base, pos, k, pi);
}

void simulateDisc(pPhyTree tree, int len, int size, double aD, double aG, double *userQ) {
    /* simulate discrete characters (binary for now) given the tree;
       use GTR-like model for each group of correlated characters */
    int i, j, l;
    double sum, pi[10]={0}, e[12]={0}, Q[100]={0};
    
    if (len <= 0) return;

    allocDisc(tree->root, len + (size < 0 ? -size : 0));
    tree->ndisc = len;
    
    if (size == -2) {
        /* simulate double-correlated characters
             [. a b 0][pi_1 0    0   0 ]
         Q = [a . 0 c][ 0  pi_2  0   0 ]
             [b 0 . d][ 0   0  pi_3  0 ]
             [0 c d .][ 0   0    0 pi_4] */
        if (userQ) {
            /* user-defined Q matrix (rescaled to a mean rate of 2) */
            for (i = 0; i < 4; i++)
                for (j = 0; j < 4; j++)
                    Q[i * 4 + j] = userQ[i * 4 + j];
            normalizeQ(Q, 4, 2.0, pi);
        }

        for (l = 0; l < len; l += 2) {
            int tries = 0;

            // start evolving from the root to the tips,
            // and keep only variable characters at the tips
            do {
                if (!userQ && tries++ % 1000000 == 0) {
                    freqDirichlet(4, aD, pi);

                    // generate a, b, c, d from gamma distribution
                    for (i = 0; i < 4; i++)
                        e[i] = rndGamma(aG, aG);
                    // set up the Q matirx
                    Q[0*4+1] = e[0] * pi[1];  Q[0*4+2] = e[1] * pi[2];
                    Q[1*4+0] = e[0] * pi[0];  Q[1*4+3] = e[2] * pi[3];
                    Q[2*4+0] = e[1] * pi[0];  Q[2*4+3] = e[3] * pi[3];
                    Q[3*4+1] = e[2] * pi[1];  Q[3*4+2] = e[3] * pi[2];
                    Q[0*4+0] = -Q[0*4+1] -Q[0*4+2];
                    Q[1*4+1] = -Q[1*4+0] -Q[1*4+3];
                    Q[2*4+2] = -Q[2*4+0] -Q[2*4+3];
                    Q[3*4+3] = -Q[3*4+1] -Q[3*4+2];
                    // and rescale the average rate to 2.0
                    sum = 0.0;
                    for(i = 0; i < 4; i++)
                        sum -= pi[i] * Q[i*4+i];
                    for(i = 0; i < 4; i++)
                        for(j = 0; j < 4; j++)
                            Q[i*4+j] = Q[i*4+j] * 2.0 / sum;
                }

                simDiscJump(tree->root, tree->base_d, l, 4, pi, Q);

                // convert 0, 1, 2, 3 to 00, 01, 10, 11
                for (i = 0; i < tree->ntips; i++) {
                    switch (tree->tips[i]->char_d[l]) {
                        case 0:
                            tree->tips[i]->char_d[l+1] = 0;
                            break;
                        case 1:
                            tree->tips[i]->char_d[l]   = 0;
                            tree->tips[i]->char_d[l+1] = 1;
                            break;
                        case 2:
                            tree->tips[i]->char_d[l]   = 1;
                            tree->tips[i]->char_d[l+1] = 0;
                            break;
                        case 3:
                            tree->tips[i]->char_d[l]   = 1;
                            tree->tips[i]->char_d[l+1] = 1;
                            break;
                        default:
                            printf("Unknown state %d at %d-th character of taxon %s\n",
                                   tree->tips[i]->char_d[l], l+1,
                                   tree->tips[i]->name);
                            exit(1);
                            break;
                    }
                }
            } while (isConstChar(tree->tips, tree->ntips, l) ||
                     isConstChar(tree->tips, tree->ntips, l+1));
        }
    }
    else if (size == -3) {
        /* simulate triple-correlated characters
             [. a b 0 i 0 0 0][pi_1 0   0   0    0   0   0   0 ]
             [a . 0 c 0 j 0 0][ 0  pi_2 0   0    0   0   0   0 ]
             [b 0 . d 0 0 k 0][ 0   0  pi_3 0    0   0   0   0 ]
         Q = [0 c d . 0 0 0 l][ 0   0   0  pi_4  0   0   0   0 ]
             [i 0 0 0 . e f 0][ 0   0   0   0  pi_5  0   0   0 ]
             [0 j 0 0 e . 0 g][ 0   0   0   0    0 pi_6  0   0 ]
             [0 0 k 0 f 0 . h][ 0   0   0   0    0   0 pi_7  0 ]
             [0 0 0 l 0 g h .][ 0   0   0   0    0   0   0 pi_8] */
        if (userQ) {
            /* user-defined Q matrix (rescaled to a mean rate of 3) */
            for (i = 0; i < 8; i++)
                for (j = 0; j < 8; j++)
                    Q[i * 8 + j] = userQ[i * 8 + j];
            normalizeQ(Q, 8, 3.0, pi);
        }

        for (l = 0; l < len; l += 3) {
            int tries = 0;

            // start evolving from the root to the tips,
            // and keep only variable characters at the tips
            do {
                if (!userQ && tries++ % 1000000 == 0) {
                    freqDirichlet(8, aD, pi);

                    // generate 12 ex. rates from gamma distribution
                    for (i = 0; i < 12; i++)
                        e[i] = rndGamma(aG, aG);
                    // set up the Q matirx
                    Q[0*8+1] = e[0] * pi[1]; Q[0*8+2] = e[1] * pi[2]; Q[0*8+4] = e[8] * pi[4];
                    Q[1*8+0] = e[0] * pi[0]; Q[1*8+3] = e[2] * pi[3]; Q[1*8+5] = e[9] * pi[5];
                    Q[2*8+0] = e[1] * pi[0]; Q[2*8+3] = e[3] * pi[3]; Q[2*8+6] = e[10]* pi[6];
                    Q[3*8+1] = e[2] * pi[1]; Q[3*8+2] = e[3] * pi[2]; Q[3*8+7] = e[11]* pi[7];
                    Q[4*8+0] = e[8] * pi[0]; Q[4*8+5] = e[4] * pi[5]; Q[4*8+6] = e[5] * pi[6];
                    Q[5*8+1] = e[9] * pi[1]; Q[5*8+4] = e[4] * pi[4]; Q[5*8+7] = e[6] * pi[7];
                    Q[6*8+2] = e[10]* pi[2]; Q[6*8+4] = e[5] * pi[4]; Q[6*8+7] = e[7] * pi[7];
                    Q[7*8+3] = e[11]* pi[3]; Q[7*8+5] = e[6] * pi[5]; Q[7*8+6] = e[7] * pi[6];
                    Q[0*8+0] = -Q[0*8+1] -Q[0*8+2] -Q[0*8+4];
                    Q[1*8+1] = -Q[1*8+0] -Q[1*8+3] -Q[1*8+5];
                    Q[2*8+2] = -Q[2*8+0] -Q[2*8+3] -Q[2*8+6];
                    Q[3*8+3] = -Q[3*8+1] -Q[3*8+2] -Q[3*8+7];
                    Q[4*8+4] = -Q[4*8+0] -Q[4*8+5] -Q[4*8+6];
                    Q[5*8+5] = -Q[5*8+1] -Q[5*8+4] -Q[5*8+7];
                    Q[6*8+6] = -Q[6*8+2] -Q[6*8+4] -Q[6*8+7];
                    Q[7*8+7] = -Q[7*8+3] -Q[7*8+5] -Q[7*8+6];
                    // and rescale the average rate to 3.0
                    sum = 0.0;
                    for(i = 0; i < 8; i++)
                        sum -= pi[i] * Q[i*8+i];
                    for(i = 0; i < 8; i++)
                        for(j = 0; j < 8; j++)
                            Q[i*8+j] = Q[i*8+j] * 3.0 / sum;
                }

                simDiscJump(tree->root, tree->base_d, l, 8, pi, Q);

                // convert 0,   1,   2,   3,   4,   5,   6,   7
                //      to 000, 001, 010, 011, 100, 101, 110, 111
                for (i = 0; i < tree->ntips; i++) {
                    switch (tree->tips[i]->char_d[l]) {
                        case 0:
                            tree->tips[i]->char_d[l+1] = 0;
                            tree->tips[i]->char_d[l+2] = 0;
                            break;
                        case 1:
                            tree->tips[i]->char_d[l]   = 0;
                            tree->tips[i]->char_d[l+1] = 0;
                            tree->tips[i]->char_d[l+2] = 1;
                            break;
                        case 2:
                            tree->tips[i]->char_d[l]   = 0;
                            tree->tips[i]->char_d[l+1] = 1;
                            tree->tips[i]->char_d[l+2] = 0;
                            break;
                        case 3:
                            tree->tips[i]->char_d[l]   = 0;
                            tree->tips[i]->char_d[l+1] = 1;
                            tree->tips[i]->char_d[l+2] = 1;
                            break;
                        case 4:
                            tree->tips[i]->char_d[l]   = 1;
                            tree->tips[i]->char_d[l+1] = 0;
                            tree->tips[i]->char_d[l+2] = 0;
                            break;
                        case 5:
                            tree->tips[i]->char_d[l]   = 1;
                            tree->tips[i]->char_d[l+1] = 0;
                            tree->tips[i]->char_d[l+2] = 1;
                            break;
                        case 6:
                            tree->tips[i]->char_d[l]   = 1;
                            tree->tips[i]->char_d[l+1] = 1;
                            tree->tips[i]->char_d[l+2] = 0;
                            break;
                        case 7:
                            tree->tips[i]->char_d[l]   = 1;
                            tree->tips[i]->char_d[l+1] = 1;
                            tree->tips[i]->char_d[l+2] = 1;
                            break;
                        default:
                            printf("Unknown state %d at %d-th character of taxon %s\n",
                                   tree->tips[i]->char_d[l], l+1,
                                   tree->tips[i]->name);
                            exit(1);
                            break;
                    }
                }
            } while (isConstChar(tree->tips, tree->ntips, l)   ||
                     isConstChar(tree->tips, tree->ntips, l+1) ||
                     isConstChar(tree->tips, tree->ntips, l+2));
        }
    }
    else  //if (size >= 2 && size <= 10) 
    {
        /* simulate independent k-state characters */
        if (userQ) {
            /* user-defined Q matrix (rescaled to a mean rate of 1) */
            for (i = 0; i < size; i++)
                for (j = 0; j < size; j++)
                    Q[i * size + j] = userQ[i * size + j];
            normalizeQ(Q, size, 1.0, pi);

            for (l = 0; l < len; l++) {
                do {
                    simDiscJump(tree->root, tree->base_d, l, size, pi, Q);
                } while (isConstChar(tree->tips, tree->ntips, l));
            }
        } else {
            for (l = 0; l < len; l++) {
                int tries = 0;
                do {
                    // a near one-hot pi (small alpha) can make the character
                    // always constant, so redraw base frequencies periodically
                    if (tries++ % 1000000 == 0)
                        freqDirichlet(size, aD, pi);
                    simDiscTrPb(tree->root, tree->base_d, l, size, pi);
                } while (isConstChar(tree->tips, tree->ntips, l));
            }
        }
    }
}
