#include "tree.h"
#include "rate.h"
#include "seqs.h"
#include "utils.h"
#include "output.h"
#include <ctype.h>
#include <math.h>
#include <stdlib.h>
#include <unistd.h>

void helpMsg(void);
void readCorrMatrix(const char *path, double *R, int n);
void readQMatrix(const char *path, double *Q, int n);

int main (int argc, char *argv[]) {
    FILE   *input = NULL, *output = NULL;
    pPhyTree tree;
    int    c, seed = -1;
    /* continuous chars */
    int    n_cont = 0, n_part_c, scale_c;
    double alpha_c, rate_c, var_c, p_mis_c;
    char  *cor_file = NULL;
    double *cor_mat = NULL;  // correlation matrix
    /* discrete chars */
    int    n_disc = 0, n_part_d, n_state;
    double alpha_d, rate_d, var_d, p_mis_d;
    double a_pi = -1.0;   // Dirichlet alpha for state freqs; <0 = equal
    double a_ex =  1.0;   // Dirichlet alpha for exchangeable rates in Q
    char  *Q_file = NULL;
    double *user_Q = NULL;  // user-defined Q matrix
    
    /* parse arguments */
    while ((c = getopt(argc, argv, "hi:o:c:d:e:f:Q:R:s:")) != -1)
    {
        switch(c) {
            case 'h':
                helpMsg();
                return 0;
            case 'i':  // input tree file
                input  = fopen(optarg, "r");
                break;
            case 'o':  // output NEXUS file
                output = fopen(optarg, "w");
                break;
            case 'c':  // continuous chars
                if (sscanf(optarg, "%d %d %d %lf %lf %lf %lf", &n_cont, &n_part_c,
                           &scale_c, &alpha_c, &rate_c, &var_c, &p_mis_c) != 7) {
                    printf("Error: -c expects 7 values:'nChar nPart scale alpha cRate rrVar pMiss'\n");
                    exit(1);
                }
                break;
            case 'd':  // discrete chars
                if (sscanf(optarg, "%d %d %d %lf %lf %lf %lf",
                           &n_disc, &n_part_d, &n_state, &alpha_d, &rate_d, &var_d, &p_mis_d) != 7) {
                    printf("Error: -d expects 7 values:'nChar nPart nState alpha cRate rrVar pMiss'\n");
                    exit(1);
                }
                break;
            case 'e':  // Dirichlet alpha for exchangeable rates in Q
                a_ex = atof(optarg);
                break;
            case 'f':  // Dirichlet alpha for state frequencies
                a_pi = atof(optarg);
                break;
            case 'Q':  // user Q matrix file for discrete characters
                Q_file = optarg;
                break;
            case 'R':  // correlation matrix file for continuous traits
                cor_file = optarg;
                break;
            case 's':  // random number seed
                seed = atoi(optarg);
                break;
        }
    }

    if (input == NULL || output == NULL) {
        printf("Error: unable to open input or output file!\n");
        helpMsg();
        exit(1);
    }
    
    if (n_cont == 0 && n_disc == 0) {
        printf("No characters specified. Use -c and/or -d.\n");
        helpMsg();
        exit(1);
    }

    if (n_cont > 0) {
        cor_mat = (double *)calloc(n_cont * n_cont, sizeof(double));
        if (!cor_mat) {
            printf("Failed to allocate correlation matrix\n");
            exit(1);
        }
        if (cor_file != NULL) {
            readCorrMatrix(cor_file, cor_mat, n_cont);
            printf("%d continuous characters\n", n_cont);
            printf("  with correlation matrix read from '%s'\n", cor_file);
        } else {
            for (int i = 0; i < n_cont; i++)
                cor_mat[i * n_cont + i] = 1.0;
            printf("%d independent continuous characters\n", n_cont);
        }
    } else if (cor_file != NULL)
        printf("Warning: -R given but no continuous characters (-c); ignored.\n");

    if (n_disc > 0) {
        if (n_state == -2)
            printf("%d double-correlated discrete characters\n",  n_disc);
        else if (n_state == -3)
            printf("%d triple-correlated discrete characters\n",  n_disc);
        else if (n_state >= 2 && n_state <= 10)
            printf("%d independent %d-state discrete characters\n", n_disc, n_state);
        else {
            printf("Error: unsupported discrete character state %d\n", n_state);
            exit(1);
        }

        if (Q_file != NULL) {
            int dim = (n_state == -2) ? 4 : (n_state == -3) ? 8 : n_state;
            user_Q = (double *)calloc(dim * dim, sizeof(double));
            if (!user_Q) {
                printf("Failed to allocate Q matrix\n");
                exit(1);
            }
            readQMatrix(Q_file, user_Q, dim);
            printf("  with user-defined Q matrix read from '%s'\n", Q_file);
        }
    } else if (Q_file != NULL)
        printf("Warning: -Q given but no discrete characters (-d); ignored.\n");

    /* start simulation */    
    setSeed(seed);

    while ((c = fgetc(input)) != EOF) {
        if (isspace(c))  continue;
        ungetc(c, input);

        /* read in rooted time tree */
        tree = readTree(input);
        // writeTree(stdout, tree);
        showTreeInfo(stdout, tree);

        /* simulate rates on tree */
        simulateRates(tree, n_cont, n_part_c, alpha_c, rate_c, var_c,
                            n_disc, n_part_d, alpha_d, rate_d, var_d);
        
        /* simulate continuous characters */
        simulateCont(tree, n_cont, cor_mat);

        /* simulate discrete characters */
        simulateDisc(tree, n_disc, n_state, a_pi, a_ex, user_Q);
        
        /* write to file */
        writeMrBayesCmd(output, tree, p_mis_c, p_mis_d, scale_c);
        
        /* free memory of trees */
        freeTree(tree);
    }

    fclose(input);
    fclose(output);
    if (cor_mat) free(cor_mat);
    if (user_Q)  free(user_Q);
    
    printf("Done!\n");
    return 0;
}

void helpMsg(void) {
    printf("Compile: gcc -o msim *.c -lm\n");
    printf("Usage: ./msim -i <input> -o <output> [options]\n");
    printf("  -i <file>  input tree file (Newick)\n");
    printf("  -o <file>  output file (NEXUS/MrBayes)\n");
    printf("  -c \"nChar nPart scale  alpha cRate rrVar pMiss\" (continuous characters)\n");
    printf("  -d \"nChar nPart nState alpha cRate rrVar pMiss\" (discrete characters)\n");
    printf("      nChar : number of characters\n");
    printf("      nPart : number of partitions (shared rate within, independent across)\n");
    printf("      scale : scaling of continuous characters in the output matrix:\n");
    printf("              1 = normalized to [0,1] (per character);\n");
    printf("              2 = standardized (subtract mean, divide by sd)\n");
    printf("              other = unscaled;\n");
    printf("      nState: type or number of states for discrete characters:\n");
    printf("              -2 = doublet binary-state correlated;\n");
    printf("              -3 = triplet binary-state correlated;\n");
    printf("              2-10 = k-state independent\n");
    printf("      alpha : shape of gamma(alpha, alpha) for relative rate variation across\n");
    printf("              characters (0 = no rate variation)\n");
    printf("      cRate : base evolutionary (clock) rate\n");
    printf("      rrVar : variance of lognormal distributed relative (clock) rate among\n");
    printf("              branches (0 = strict clock)\n");
    printf("      pMiss : proportion of (randomly) missing data\n");
    printf("  -e <alpha> Dirichlet alpha for exchangeable rates in Q (default: 1.0)\n");
    printf("  -f <alpha> Dirichlet alpha for state frequencies in Q (default: <0 = equal)\n");
    printf("  -Q <file>  user-defined Q matrix for discrete characters, overrides -e/-f\n");
    printf("             size is 4*4 if nState=-2, 8*8 if nState=-3, else nState*nState;\n");
    printf("             (need not be normalized, rescaled to unit mean rate in code)\n");
    printf("  -R <file>  nChar*nChar correlation matrix for continuous characters\n");
    printf("  -s <int>   random number seed (default: time-based)\n");
    printf("  -h         print this help message and exit\n");
}

/* read a n*n correlation matrix from a whitespace-delimited text file */
void readCorrMatrix(const char *path, double *R, int n)
{
    int i, j;
    FILE *fp = fopen(path, "r");
    if (!fp) {
        printf("Error: cannot open correlation matrix file '%s'\n", path);
        exit(1);
    }
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            if (fscanf(fp, "%lf", &R[i * n + j]) != 1) {
                printf("Error: expected %d*%d = %d values in '%s'\n",
                       n, n, n * n, path);
                exit(1);
            }
    fclose(fp);
    /* basic validation */
    for (i = 0; i < n; i++) {
        if (R[i * n + i] < 1.0 - 1e-8 || R[i * n + i] > 1.0 + 1e-8) {
            printf("Error: diagonal element [%d][%d] = %g, expected 1.0\n",
                   i, i, R[i * n + i]);
            exit(1);
        }
        for (j = 0; j < i; j++) {
            if (R[i * n + j] < -1.0 || R[i * n + j] > 1.0) {
                printf("Error: element [%d][%d] = %g out of [-1,1]\n",
                       i, j, R[i * n + j]);
                exit(1);
            }
            if (fabs(R[i * n + j] - R[j * n + i]) > 1e-8) {
                printf("Error: matrix not symmetric: [%d][%d]=%g vs [%d][%d]=%g\n",
                       i, j, R[i * n + j], j, i, R[j * n + i]);
                exit(1);
            }
        }
    }
}

/* read a n*n user-defined Q matrix (rate matrix) from a whitespace-delimited
   text file; diagonal values are ignored and recomputed, and the matrix is
   rescaled to a unit mean rate elsewhere (in simulateDisc) */
void readQMatrix(const char *path, double *Q, int n)
{
    int i, j;
    FILE *fp = fopen(path, "r");
    if (!fp) {
        printf("Error: cannot open Q matrix file '%s'\n", path);
        exit(1);
    }
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            if (fscanf(fp, "%lf", &Q[i * n + j]) != 1) {
                printf("Error: expected %d*%d = %d values in '%s'\n",
                       n, n, n * n, path);
                exit(1);
            }
    fclose(fp);
    /* basic validation: off-diagonal rates must be non-negative */
    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            if (i != j && Q[i * n + j] < 0.0) {
                printf("Error: off-diagonal element [%d][%d] = %g must be >= 0\n",
                       i, j, Q[i * n + j]);
                exit(1);
            }
}
