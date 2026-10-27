//
// adapted from https://caps.gsfc.nasa.gov/simpson/software/m44inv_f90.txt
//
#include <math.h>

int cmx_inv4(double *a, double *ainv, int *ok_flag__)
{
/* **************************************************************************************** 
 *  m44inv  -  compute the inverse of a 4x4 matrix. 

 *  a       = input 4x4 matrix to be inverted 
 *  ainv    = output 4x4 inverse of matrix a 
 *  ok_flag = (output) .true. if the input matrix could be inverted, and .false. if the input matrix is singular. 
 * **************************************************************************************** */

    static double eps=1e-10;

    const double a11 = a[ 0];
    const double a12 = a[ 4];
    const double a13 = a[ 8];
    const double a14 = a[12];
    const double a21 = a[ 1];
    const double a22 = a[ 5];
    const double a23 = a[ 9];
    const double a24 = a[13];
    const double a31 = a[ 2];
    const double a32 = a[ 6];
    const double a33 = a[10];
    const double a34 = a[14];
    const double a41 = a[ 3];
    const double a42 = a[ 7];
    const double a43 = a[11];
    const double a44 = a[15];

    const double det = a11*(a22*(a33*a44 - a34*a43)
                            + a23*(a34*a42 - a32*a44)
                            + a24*(a32*a43 - a33*a42))
                     - a12*(a21*(a33*a44 - a34*a43)
                            + a23*(a34*a41 - a31*a44)
                            + a24*(a31*a43 - a33*a41))
                     + a13*(a21*(a32*a44 - a34*a42)
                            + a22*(a34*a41 - a31*a44)
                            + a24*(a31*a42 - a32*a41))
                     - a14*(a21*(a32*a43 - a33*a42)
                            + a22*(a33*a41 - a31*a43)
                            + a23*(a31*a42 - a32*a41));

    if (fabs(det) <= eps) {
       *ok_flag__ = -1;
    }
    double cofactor[16];
    cofactor[ 0] = a22*(a33*a44 - a34*a43)
                 + a23*(a34*a42 - a32*a44)
                 + a24*(a32*a43 - a33*a42);
    cofactor[ 4] = a21*(a34*a43 - a33*a44)
                 + a23*(a31*a44 - a34*a41)
                 + a24*(a33*a41 - a31*a43);
    cofactor[ 8] = a21*(a32*a44 - a34*a42)
                 + a22*(a34*a41 - a31*a44)
                 + a24*(a31*a42 - a32*a41);
    cofactor[12] = a21*(a33*a42 - a32*a43)
                 + a22*(a31*a43 - a33*a41)
                 + a23*(a32*a41 - a31*a42);
    cofactor[ 1] = a12*(a34*a43 - a33*a44)
                 + a13*(a32*a44 - a34*a42)
                 + a14*(a33*a42 - a32*a43);
    cofactor[ 5] = a11*(a33*a44 - a34*a43)
                 + a13*(a34*a41 - a31*a44)
                 + a14*(a31*a43 - a33*a41);
    cofactor[ 9] = a11*(a34*a42 - a32*a44)
                 + a12*(a31*a44 - a34*a41)
                 + a14*(a32*a41 - a31*a42);
    cofactor[13] = a11*(a32*a43 - a33*a42)
                 + a12*(a33*a41 - a31*a43)
                 + a13*(a31*a42 - a32*a41);
    cofactor[ 2] = a12*(a23*a44 - a24*a43)
                 + a13*(a24*a42 - a22*a44)
                 + a14*(a22*a43 - a23*a42);
    cofactor[ 6] = a11*(a24*a43 - a23*a44)
                 + a13*(a21*a44 - a24*a41)
                 + a14*(a23*a41 - a21*a43);
    cofactor[10] = a11*(a22*a44 - a24*a42)
                 + a12*(a24*a41 - a21*a44)
                 + a14*(a21*a42 - a22*a41);
    cofactor[14] = a11*(a23*a42 - a22*a43)
                 + a12*(a21*a43 - a23*a41)
                 + a13*(a22*a41 - a21*a42);
    cofactor[ 3] = a12*(a24*a33 - a23*a34)
                 + a13*(a22*a34 - a24*a32)
                 + a14*(a23*a32 - a22*a33);
    cofactor[ 7] = a11*(a23*a34 - a24*a33)
                 + a13*(a24*a31 - a21*a34)
                 + a14*(a21*a33 - a23*a31);
    cofactor[11] = a11*(a24*a32 - a22*a34)
                 + a12*(a21*a34 - a24*a31)
                 + a14*(a22*a31 - a21*a32);
    cofactor[15] = a11*(a22*a33 - a23*a32)
                 + a12*(a23*a31 - a21*a33)
                 + a13*(a21*a32 - a22*a31);

    for (int i__ = 1; i__ <= 4; ++i__)
        for (int j = 1; j <= 4; ++j)
            ainv[j + (i__ << 2) - 5] = cofactor[i__ + (j << 2) - 5] / det;

    *ok_flag__ = 0;
    return 0;
}

