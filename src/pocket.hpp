#pragma once
#include <algorithm>
#include <cmath>
#include <cstring>
#include <vector>

// A block of the grid that is only partly made of plastic, in any shape: its stiffness is the integral over exactly that plastic.
// So printed lines keep their thickness although the blocks are about as large as the lines, and pockets of the infill stay empty.
// The movement inside is linear between the 8 corners, plus 9 bulges (Wilson, Taylor) so that thin walls can bend.
// Everything in the integral is a polynomial, so 27 moments of the plastic are enough: the averages of x^a y^b z^c, a b c = 0..2.
struct PocketMath {
	typedef double Moments[27]; // of the plastic, coordinates -0.5..0.5 inside of the block; [0]: how much of the block is plastic
	double h[3], volume, C[6][6];
	double B[8][6][33];         // stretch = sum of B[p] x^(p&1) y^(p>>1&1) z^(p>>2); 24 movements of the corners, 9 bulges
	std::vector<double> T;      // 27 x upper half of 33 x 33
	static int moment(int p, int q) { return (p&1)+(q&1)+3*((p>>1&1)+(q>>1&1))+9*((p>>2)+(q>>2)); }
	static int half(int i, int j) { return i<=j ? i*(65-i)/2+j : j*(65-j)/2+i; } // of 33
	static int packed(int i, int j) { return i<=j ? i*(47-i)/2+j : j*(47-j)/2+i; } // of 24

	PocketMath(const double size[3], const double stiffness[6][6]) : T(27*561, 0.0) {
		static const int cx[8]={0,1,0,1,0,1,0,1}, cy[8]={0,0,1,1,0,0,1,1}, cz[8]={0,0,0,0,1,1,1,1};
		for(int a=0; a<3; a++) h[a] = size[a];
		volume = h[0]*h[1]*h[2];
		memcpy(C, stiffness, sizeof(C));
		memset(B, 0, sizeof(B));
		for(int a=0; a<8; a++) {
			const double s[3] = {cx[a] ? 1.0 : -1.0, cy[a] ? 1.0 : -1.0, cz[a] ? 1.0 : -1.0};
			for(int d=0; d<3; d++) { // slope of (1/2+sx x)(1/2+sy y)(1/2+sz z) along d
				const int e=(d+1)%3, f=(d+2)%3;
				for(int i=0; i<2; i++) for(int j=0; j<2; j++) {
					const int p = (i<<e)|(j<<f);
					row(p, d, 3*a, s[d]/h[d]*(i ? s[e] : 0.5)*(j ? s[f] : 0.5));
				}
			}
		}
		for(int d=0; d<3; d++) row(1<<d, d, 24+3*d, -8/h[d]); // slope of 1-4 x^2
		for(int p=0; p<8; p++) for(int q=0; q<8; q++) {
			double* const t = &T[561*moment(p, q)];
			for(int i=0; i<33; i++) {
				double c[6];
				for(int b=0; b<6; b++) { c[b] = 0; for(int a=0; a<6; a++) c[b] += B[p][a][i]*C[a][b]; }
				for(int j=i; j<33; j++) for(int b=0; b<6; b++) t[half(i, j)] += volume*c[b]*B[q][b][j];
			}
		}
	}
	// K: upper half of 24 x 24. M: movement of the corners -> bulges
	void solve(const Moments& m, double K[300], double M[9][24], double mean[6][9]) const {
		double F[561];
		std::fill(F, F+561, 0.0);
		for(int k=0; k<27; k++) if(m[k]!=0) { const double* const t = &T[561*k]; const double w = m[k]; for(int i=0; i<561; i++) F[i] += w*t[i]; }
		static const int single[8] = {0, 1, 3, 4, 9, 10, 12, 13};
		double corners[6][24]={}, stress[6][9]={};
		memset(mean, 0, sizeof(double)*54);
		for(int p=0; p<8; p++) for(int a=0; a<6; a++) {
			const double w = m[single[p]]/m[0];
			for(int j=0; j<24; j++) corners[a][j] += w*B[p][a][j];
			for(int j=0; j<9; j++) mean[a][j] += w*B[p][a][24+j];
		}
		for(int a=0; a<6; a++) for(int b=0; b<6; b++) for(int j=0; j<9; j++) stress[a][j] += volume*m[0]*C[a][b]*mean[b][j];
		// bulges must not stretch the plastic on average, otherwise an even pull would come out wrong
		double A[9][33], L[9][24], size[9];
		for(int i=0; i<9; i++) {
			for(int j=0; j<9; j++) { double t = F[half(24+i, 24+j)]; size[i] = i==j ? t : size[i]; for(int a=0; a<6; a++) t -= stress[a][i]*mean[a][j]; A[i][j] = t; }
			for(int j=0; j<24; j++) { double t = F[half(j, 24+i)]; for(int a=0; a<6; a++) t -= stress[a][i]*corners[a][j]; A[i][9+j] = L[i][j] = t; }
		}
		for(int i=0; i<9; i++) {
			if(!(A[i][i]>1e-5*size[i])||!(size[i]>0)) { // the plastic is so thin that this bulge does nothing
				for(int j=0; j<33; j++) A[i][j] = 0;
				for(int k=0; k<9; k++) A[k][i] = 0;
				continue;
			}
			const double p = 1/A[i][i];
			for(int j=0; j<33; j++) A[i][j] *= p;
			for(int k=0; k<9; k++) if(k!=i&&A[k][i]!=0) { const double f = A[k][i]; for(int j=0; j<33; j++) A[k][j] -= f*A[i][j]; }
		}
		for(int i=0; i<9; i++) for(int j=0; j<24; j++) M[i][j] = A[i][9+j];
		if(K) for(int i=0; i<24; i++) for(int j=i; j<24; j++) { double t = F[half(i, j)]; for(int k=0; k<9; k++) t -= L[k][i]*M[k][j]; K[packed(i, j)] = t; }
	}
	void stretch(const double at[3], const double M[9][24], const double mean[6][9], double S[6][24]) const { // movement of the corners -> stretch at a place
		double bulge[6][9];
		for(int a=0; a<6; a++) { for(int j=0; j<24; j++) S[a][j] = 0; for(int j=0; j<9; j++) bulge[a][j] = -mean[a][j]; }
		for(int p=0; p<8; p++) {
			const double w = (p&1 ? at[0] : 1)*(p&2 ? at[1] : 1)*(p&4 ? at[2] : 1);
			for(int a=0; a<6; a++) { for(int j=0; j<24; j++) S[a][j] += w*B[p][a][j]; for(int j=0; j<9; j++) bulge[a][j] += w*B[p][a][24+j]; }
		}
		for(int a=0; a<6; a++) for(int k=0; k<9; k++) if(bulge[a][k]!=0) for(int j=0; j<24; j++) S[a][j] -= bulge[a][k]*M[k][j];
	}
private:
	void row(int p, int d, int j, double v) { // the slope along d of the three movements j, j+1, j+2
		static const int pull[3]={0, 1, 2}, shear[3][3]={{-1, 3, 5}, {3, -1, 4}, {5, 4, -1}};
		for(int g=0; g<3; g++) B[p][g==d ? pull[d] : shear[g][d]][j+g] += v;
	}
};
