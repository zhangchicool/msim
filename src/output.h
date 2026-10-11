#ifndef output_h
#define output_h

#include "tree.h"

void writeMrBayesCmd(FILE* fp, pPhyTree tree, double p_mis_c, double p_mis_d, int scale);

#endif /* output_h */
