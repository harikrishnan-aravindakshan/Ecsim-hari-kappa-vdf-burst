#include <stdio.h>

// Simplified mock definitions
class Collective {
public:
    double getK_Kappa(int i) { return 2.5; }
};

class Particles3Dcomm {
protected:
    double k_kappa;
    int ns;
    int rank;
    
public:
    void setKappa(double val) { k_kappa = val; }
};

class Particles3D : public Particles3Dcomm {
public:
    Particles3D();
    void KappaDoubleGEM();
};

Particles3D::Particles3D() {
    rank = 0;
    ns = 1;
    // kappa will be initialized during allocate()
}

void Particles3D::KappaDoubleGEM() {
    double delta = 1.0;
    // Use the k_kappa member variable that's already initialized
    delta = delta * (k_kappa/(k_kappa-1.5));
    printf("Delta: %f\n", delta);
}

int main() {
    Particles3D particles;
    // Simulate allocate setting k_kappa
    particles.setKappa(2.5);
    particles.KappaDoubleGEM();
    return 0;
}
