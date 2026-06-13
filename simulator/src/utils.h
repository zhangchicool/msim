#ifndef utils_h
#define utils_h

void setSeed(int);
double rndu(void);
double rndExp(double lambda);
double rndNormal(double mu, double sigma);
double rndLogNormal(double mu, double sigma);
double rndGamma(double a, double b);
double rndBeta(double p, double q);

int  mat_chol(double *A, double *L, int n);
void rndMVN(double *x, double *mu, double *V,
            double *L, double *z, int n);

#endif /* utils_h */
