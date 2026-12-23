#ifndef SMOOTH_KERNEL_H
#define SMOOTH_KERNEL_H

#include <cmath>

// Kernel data prepared from configured param.nSmooth before a smoothing pass.
// Gathered counts do not change the selected coefficients or self correction.
// The kernel type is chosen at compile time; M4 and M6 need no prepared state.
//
// The default OPTIMIZEDKERNEL will choose O_32,O_64 or O_256 kernel based on given param.nSmooth 
// to give the best performant kernel in each regime (see Wissing et al. 2025)

struct SmoothKernel {
#if OPTIMIZEDKERNEL == 1
    int family;
    double norm, Wzero;
    double c0, c1, c2, c3, c4, c5, c6, c7, c8;
    double dc[9], ddc[8]; ///< Polynomial derivative factors prepared once

    SmoothKernel() : family(0), norm(0), Wzero(1),
        c0(0), c1(0), c2(0), c3(0), c4(0), c5(0), c6(0), c7(0), c8(0) {
        for (int i=0; i<9; ++i) dc[i] = 0.0;
        for (int i=0; i<8; ++i) ddc[i] = 0.0;
    }

    void setup(int nSmooth) {
        Wzero = 1.0;
        if (nSmooth <= 32) {
            family = 32;
#ifndef CORRPARTITION
            const double n16=0.7765625;
            const double n24=0.85302734;
            const double n32=0.86884766;
            if(nSmooth<=16) Wzero=(n16-0.40)/(14)*(nSmooth-2)+0.40;
            else if(nSmooth<=24) Wzero=(n24-n16)/8*(nSmooth-16)+n16;
            else if(nSmooth<=32) Wzero=(n32-n24)/8*(nSmooth-24)+n24;
#else
            Wzero = 0.86884766;
#endif
            norm=(3.0702399143211334/8./M_1_PI);
            c0=-15.178969768800927;
            c1=73.51866968356427;
            c2=-257.63874599152774;
            c3=645.4937717480914;
            c4=-1078.589778178365;
            c5=1171.7510466338265;
            c6=-797.951908267712;
            c7=310.1744769215709;
            c8=-52.578562780647644;
        }
        else if (nSmooth <= 96) {
            family = 64;
#ifndef CORRPARTITION
            const double n32=0.93710937;
            const double n48=0.94462891;
            const double n64=0.95146484;
            const double n96=0.96054687;
            if(nSmooth<=48) Wzero=(n48-n32)/16*(nSmooth-32)+n32;
            else if(nSmooth<=64) Wzero = (n64-n48)/16*(nSmooth-48)+n48;
            else if(nSmooth<=96) Wzero = (n96-n64)/32*(nSmooth-64)+n64;
#else
            Wzero = 0.95146484;
#endif
            norm=(3.1160348893350283/8./M_1_PI);
            c0=-10.794751909300937;
            c1=34.923977443679455;
            c2=-85.66799299517906;
            c3=148.65227923861258;
            c4=-124.78847965696686;
            c5=-11.062047962891707;
            c6=104.26365151520089;
            c7=-73.55050556719418;
            c8=17.023869894040175;
        }
        else {
            family = 256;
#ifndef CORRPARTITION
            const double n96=0.99023438;
            const double n128=0.99355469;
            const double n192=0.99746094;
            const double n256=0.99814453;
            const double n512=0.99931641;
            if(nSmooth<=128) Wzero = (n128-n96)/32*(nSmooth-96)+n96;
            else if(nSmooth<=192) Wzero = (n192-n128)/64*(nSmooth-128)+n128;
            else if(nSmooth<=256) Wzero = (n256-n192)/64*(nSmooth-192)+n192;
            else if(nSmooth<=512) Wzero = (n512-n256)/256*(nSmooth-256)+n256;
#else
            Wzero = 0.99023438;
#endif
            norm=(3.3158322817560615/8./M_1_PI);
            c0=-6.94709887927258;
            c1=0.6116847826437315;
            c2=40.605173332308;
            c3=-109.39383705074306;
            c4=199.68569324945807;
            c5=-269.18551329586074;
            c6=230.97653909776236;
            c7=-108.50616849023058;
            c8=21.153527253935298;
        }
        const double coefficients[9] = {c0,c1,c2,c3,c4,c5,c6,c7,c8};
        for (int i=0; i<9; ++i) dc[i] = coefficients[i]*(i+2);
        for (int i=0; i<8; ++i) ddc[i] = coefficients[i+1]*((i+1)*(i+3));
    }

    template <typename Pupper> void pup(Pupper &p) {
        p|family;
        p|norm;
        p|Wzero;
        p|c0; p|c1; p|c2; p|c3; p|c4;
        p|c5; p|c6; p|c7; p|c8;
        for (int i=0; i<9; ++i) p|dc[i];
        for (int i=0; i<8; ++i) p|ddc[i];
    }
#elif WENDLAND == 1
    double Wzero;
    bool useM4;

    SmoothKernel() : Wzero(1.0), useM4(false) {}

    void setup(int nSmooth) {
        useM4 = nSmooth < 32;
        Wzero = useM4 ? 1.0 : 1.0 - 0.01342*std::pow(nSmooth*0.01, -1.579);
    }

    template <typename Pupper> void pup(Pupper &p) {
        p|Wzero;
        p|useM4;
    }
#elif WENDLANDC2 == 1
    double Wzero;

    SmoothKernel() : Wzero(1.0) {}

    // Dehnen & Aly (2012) self-contribution correction for Wendland C2.
    void setup(int nSmooth) {
        Wzero = 1.0 - 0.0294*std::pow(nSmooth*0.01, -0.977);
    }

    template <typename Pupper> void pup(Pupper &p) {
        p|Wzero;
    }
#else
    void setup(int) {}
    template <typename Pupper> void pup(Pupper &) {}
#endif
};

#endif
