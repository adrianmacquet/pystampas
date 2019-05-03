
#include <vector>
#include <complex>



class Seed 
{
    public :

    Seed(double, double, double, double, double, double);
    double GetStart();
    double GetStop();
    double GetFmin();
    double GetFmax();
    double GetDeltaT();
    double GetDeltaF();    

    private:

    double time, frequency;
    double deltaT, deltaF;
    double real, im;
};


double distance(Seed s1, Seed s2, double dt, double df);
std::vector<std::vector<Seed>> burstegard(std::vector<Seed>, int r, int min_pix, double dt, double df);

