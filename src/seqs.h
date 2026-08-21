#ifndef seqs_h
#define seqs_h

#include "tree.h"

void simulateCont(pPhyTree tree, int len, double *R);
void simulateDisc(pPhyTree tree, int len, int size, double aD, double aG, double *userQ);

#endif
