#include "burstegard.h"
#include <vector>
#include <cmath>
#include <complex>
using namespace std;

int main()
{

    return 0;
}


//---- CLASS SEED ----//

Seed::Seed(double t, double f, double dt, double df, double r, double i)
{
    time = t;
    frequency = f;
    deltaT = dt;
    deltaF = df;
    real = r;
    im = i;
}

double Seed::GetStart()
{
    return time;
}

double Seed::GetFmin()
{
    return frequency;
}
double Seed::GetFmax()
{
    return frequency + deltaF;
}

double Seed::GetDeltaT()
{
    return deltaT;
}
double Seed::GetDeltaF()
{
    return deltaF;
}
double Seed::GetStop()
{
    return time + deltaT;
}

//---- MAIN FUNCTION ----//

/* burstegard
input :
----------
seeds   : array of all seeds that have been selected by pixelselect()
r       : clustering radius
min_pix : minimum number of pixels for one cluster

Output
----------
cluster_list : array of clusters (a cluster is represented by an array of Seed)

*/
vector<vector<Seed>> burstegard(vector<Seed> seeds, int r, int min_pix, double dt, double df)
{

    double start, stop, fmin, fmax;
    int i_seed, i_pixel;
    vector<Seed> cluster;
    vector<vector<Seed>> cluster_list;

    while(seeds.size() > 0)
    {
        cluster.clear();     
        Seed current_seed = seeds[0];
        
        cluster.push_back(current_seed);
        seeds.erase(seeds.begin());

        // Define cluster boundaries
        start = current_seed.GetStart();
        stop = current_seed.GetStop();
        fmin = current_seed.GetFmin();
        fmax = current_seed.GetFmax();

        i_seed = 0; // index of the current seed in cluster

        while(i_seed < cluster.size())
        {
            current_seed = cluster[i_seed];
            i_pixel = 0; //index of the pixel in seeds wich will be compared to current_seed.

            while(i_pixel < seeds.size())
            {
                Seed pixel = seeds[i_pixel];

                // Case 1 : pixel is too far away in the past -> Skip to next pixel
                if((start - pixel.GetStop()) / dt > r)
                {
                    i_pixel ++;
                    continue;
                } 

                // Case 2 : pixel is too far away in the future -> Clustering complete for this seed, skip to next seed
                if((pixel.GetStart() - stop) / dt > r)
                {
                    break;
                } 

                
                if(distance(current_seed,pixel, dt, df) <= r)
                {
                    // Add pixel to cluster
                    cluster.push_back(pixel);
                    // Remove pixel from the list of seeds
                    seeds.erase(seeds.begin() + i_pixel);
                    start = min(start, pixel.GetStart());
                    stop = max(stop, pixel.GetStop());                 
                    fmin = min(start, pixel.GetFmin());
                    fmax = min(start, pixel.GetFmax());

                }
                


            }

        }

        // If there is enough pixels, a cluster is created
        if(cluster.size() >= min_pix)
        {
          
            cluster_list.push_back(cluster);

        }

    }
    return cluster_list;
}

double distance(Seed s1, Seed s2, double dt, double df)
{
    double res = 0.0;

    double x1 = 0.5*(s1.GetStart()+s1.GetStop());
    double y1 = 0.5*(s1.GetFmin()+s1.GetFmax());
    double x2 = 0.5*(s2.GetStart()+s2.GetStop());
    double y2 = 0.5*(s2.GetFmin()+s2.GetFmax());
    
    res = pow((x1 - x2) / dt , 2) + pow((y1 - y2) / df , 2);


    return sqrt(res);

}



