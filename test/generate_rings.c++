// This code generates a melt of rings and linear polymers
// The rings are made of nr beads and the linear polymers of nl beads
// The rings are mr and the linear polymers are ml
// The polymers are placed in a box of size L
 
//HOW TO USE IT
//c++ Gen_Poly.c++ -o Gen_Poly
// ./Gen_Poly n_polymers m_length L_size_of_box
using namespace std;
#include<iostream>
#include<math.h>
#include<stdlib.h>
#include<fstream>
#include<sstream>
#include<vector> 
#include <unistd.h>
#include<ctime>

int InitialConfg=0;

int bond1=2;
int ang1=3;
int c=1;
int nb=1;
int na=1;

const int npolymax=500;
const int nbeadsmax=2048;

int bond[npolymax*nbeadsmax][2];
int angle[npolymax*nbeadsmax][3];
double position[npolymax][nbeadsmax][3];

int reps;
int nbond=0;
int nangle=0;


int main(int argc, char* argv[]){

    cout << "Input argv: argv[1]:mr argv[2]=nr argv[1]:ml argv[2]=nl argv[3]=L" << endl;
    srand(time(NULL));

    int nr, mr, nl, ml;

    mr = atoi(argv[1]);
    nr = atoi(argv[2]);
    ml = atoi(argv[3]);
    nl = atoi(argv[4]);

    double L = atof(argv[5]);

    ofstream writeW;
    stringstream writeFileW;
    writeFileW << "melt.ring.l" << L << "mr" << mr << "nr" << nr << "ml" << ml << "nl" << nl;
    writeW.open(writeFileW.str().c_str());

    ///////////////////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////////////////

for (reps = 0; reps < mr; reps++)
{
    // sleep(0.5);
    cout << reps << endl;

    //////////////////////////////////////////////////////////////
    ////////		MAKE POLYMER     /////////////////////
    //////////////////////////////////////////////////////////////
    cout << "BONDS" << endl;
    int cumulative = 0;
    for (int rr = 0; rr < reps; rr++)
        cumulative += nr;
    int nbeadT = 0;
    for (int i = 0; i <= nr - 1; i++)
    {
        nbeadT++;
        // cout << " if " <<endl;
        if (i < nr - 1)
        {
            bond[nbond][0] = i + cumulative;
            bond[nbond][1] = i + 1 + cumulative;
        }
        if (i == nr - 1)
        {
            bond[nbond][0] = i + cumulative;
            bond[nbond][1] = i + 1 + cumulative - nr;
        }
        nbond++;
        // cout << nbond << " " << i << endl;
    }

    for (int i = 0; i <= nr - 1; i++)
    {
        if (i < nr - 2)
        {
            angle[nangle][0] = i + cumulative;
            angle[nangle][1] = i + 1 + cumulative;
            angle[nangle][2] = i + 2 + cumulative;
        }
        if (i == nr - 2)
        {
            angle[nangle][0] = i + cumulative;
            angle[nangle][1] = i + 1 + cumulative;
            angle[nangle][2] = i + 2 + cumulative - nr;
        }
        if (i == nr - 1)
        {
            angle[nangle][0] = i + cumulative;
            angle[nangle][1] = i + 1 + cumulative - nr;
            angle[nangle][2] = i + 2 + cumulative - nr;
        }

        nangle++;
    }

    cout << "MAKING THE POLYMER ..." << endl;
    ///////////////////////////////////////////////////////////
    // make polymer
    double theta[2];
    double phi[2];
    double non1 = ((double)(rand()) / ((double)(RAND_MAX)));
    double non = ((double)(rand()) / ((double)(RAND_MAX)));

    ///////////////////////////////////////////////////////////////////////////
    // RING
    ///////////////////////////////////////////////////////////////////////////
    double zshift;
    double yshift;
    double xshift;
    for (int m = 0; m < nr; m++)
    {
        if (m == 0)
        {
            xshift = ((double)(rand()) / ((double)(RAND_MAX))) * L - L / 2.;
            yshift = ((double)(rand()) / ((double)(RAND_MAX))) * L - L / 2.;
            zshift = ((double)(rand()) / ((double)(RAND_MAX))) * L - L / 2.;
            cout << xshift << " " << yshift << endl;
        }
        position[reps][m][0] = nr / 20. * cos(m * 1.0 / nr * 2.0 * M_PI) + xshift;
        position[reps][m][1] = nr / 20. * sin(m * 1.0 / nr * 2.0 * M_PI) + yshift;
        position[reps][m][2] = zshift;
    }

    // Check that the generated positions are all inside the box
    int flagok = 1;
    int m = 0;

    while ((flagok == 1) && (m < nr))
    {
        flagok = 0;

        float lob = -0.5 * L + 4;
        float hib = 0.5 * L - 4;

        // If positions are inside box, exit while loop
        if ((position[reps][m][0] > lob) && (position[reps][m][0] < hib))
        {
            if ((position[reps][m][1] > lob) && (position[reps][m][1] < hib))
            {
                if ((position[reps][m][2] > lob) && (position[reps][m][2] < hib))
                {
                    flagok = 1;
                }
            }
        }

        m++;
    }

    if (flagok == 0)
    {
        reps--;
        nbond -= nr;
        nangle -= nr;
        cout << "REJECTED Ring" << reps << endl;
    }
    else
        cout << "DONE Ring" << reps << endl;
} // close loop over reps

for (reps = mr; reps < ml+mr; reps++)
{
    // sleep(0.5);
    cout << reps << endl;

    //////////////////////////////////////////////////////////////
    ////////		MAKE POLYMER     /////////////////////
    //////////////////////////////////////////////////////////////
    cout << "BONDS" << endl;
    int cumulative = nr*mr;
    for (int rr = mr; rr < reps; rr++)
        cumulative += nl;
    int nbeadT = 0;
    for (int i = 0; i < nl - 1; i++)
    {
        nbeadT++;
        // cout << " if " <<endl;

        bond[nbond][0] = i + cumulative;
        bond[nbond][1] = i + 1 + cumulative;

        nbond++;
        // cout << nbond << " " << i << endl;
    }

    for (int i = 0; i < nl - 2; i++)
    {

        angle[nangle][0] = i + cumulative;
        angle[nangle][1] = i + 1 + cumulative;
        angle[nangle][2] = i + 2 + cumulative;

        nangle++;
    }

    cout << "MAKING THE POLYMER ..." << endl;
    ///////////////////////////////////////////////////////////
    // make polymer
    double theta[2];
    double phi[2];
    double non1 = ((double)(rand()) / ((double)(RAND_MAX)));
    double non = ((double)(rand()) / ((double)(RAND_MAX)));

    ///////////////////////////////////////////////////////////////////////////
    // RING
    ///////////////////////////////////////////////////////////////////////////
    double zshift;
    double yshift;
    double xshift;
    for (int m = 0; m < nl; m++)
    {
        if (m == 0)
        {
            xshift = ((double)(rand()) / ((double)(RAND_MAX))) * L - L / 2.;
            yshift = ((double)(rand()) / ((double)(RAND_MAX))) * L - L / 2.;
            zshift = ((double)(rand()) / ((double)(RAND_MAX))) * L - L / 2.;
            cout << xshift << " " << yshift << endl;
        }
        position[reps][m][0] = nl / 20. * cos(m * 1.0 / nl * 2.0 * M_PI) + xshift;
        position[reps][m][1] = nl / 20. * sin(m * 1.0 / nl * 2.0 * M_PI) + yshift;
        position[reps][m][2] = zshift;
    }

    // Check that the generated positions are all inside the box
    int flagok = 1;
    int m = 0;

    while ((flagok == 1) && (m < nl))
    {
        flagok = 0;

        float lob = -0.5 * L + 4;
        float hib = 0.5 * L - 4;

        // If positions are inside box, exit while loop
        if ((position[reps][m][0] > lob) && (position[reps][m][0] < hib))
        {
            if ((position[reps][m][1] > lob) && (position[reps][m][1] < hib))
            {
                if ((position[reps][m][2] > lob) && (position[reps][m][2] < hib))
                {
                    flagok = 1;
                }
            }
        }

        m++;

    }

    if (flagok == 0)
    {
        reps--;
        nbond-=nl-1;
        nangle-=nl-2;
        cout<< "REJECTED Linear" << reps << endl;
    }
    else
        cout << "DONE Linear" << reps << endl;

} // close loop over reps

////////////////////////////////////////////////////
////////		WRITE FILE     /////////////////////
////////////////////////////////////////////////////
int totb=ml*nl + mr*nr;
writeW<< "LAMMPS data file from restart file: timestep = 0,\t procs = 1"<<endl;
writeW << totb << " atoms "<<endl;
writeW << nbond << " bonds "<<endl;
writeW << nangle << " angles "<<endl;
writeW << "\n";
writeW << 2 << " atom types "<<endl;
writeW << 1 << " bond types "<<endl;
writeW << 1 << " angle types "<<endl;
writeW << "\n";
writeW << -L/2.0 << " " << (L-L/2.0) << " xlo xhi"<<endl;
writeW << -L/2.0 << " " << (L-L/2.0) << " ylo yhi"<<endl;
writeW << -L/2.0 << " " << (L-L/2.0) << " zlo zhi"<<endl; ///TO BE CHANGED!!!
//
writeW << "\nMasses \n"<<endl;
for(int j=1; j<=2;j++) writeW << j << " " << 1 << endl; 
 //
int cc=1;
writeW << "\nAtoms \n"<<endl;

for (int nn = 0; nn < mr; nn++)
{
    for (int m = 0; m < nr; m++)
    {
        
        writeW << cc << " " << nn + 1 << " " << 1 << " " << position[nn][m][0] << " " << position[nn][m][1] << " " << position[nn][m][2] << " " << 0 << " " << 0 << " " << 0 << endl;

        cc++;
    }
}
for (int nn = mr; nn < ml+mr; nn++)
{
    for (int m = 0; m < nl; m++)
    {
        if ((m == 0) || (m == nl - 1))
        {

            writeW << cc << " " << nn + 1 << " " << 2 << " " << position[nn][m][0] << " " << position[nn][m][1] << " " << position[nn][m][2] << " " << 0 << " " << 0 << " " << 0 << endl;
        }

        else
        {

            writeW << cc << " " << nn + 1 << " " << 1 << " " << position[nn][m][0] << " " << position[nn][m][1] << " " << position[nn][m][2] << " " << 0 << " " << 0 << " " << 0 << endl;
        }

        cc++;
    }
}
///////////////////////////////////////////////////////////
//FINISHED POLYMER
///////////////////////////////////////////////////////////

writeW << endl;
writeW << endl;
writeW << "\n Velocities \n" <<endl;
for(int j=0;j<totb; j++) writeW<<j+1 << " "<<0 << " "<<0<<" "<<0 <<endl;

writeW << endl;
writeW << "\n Bonds \n"<<endl; 
for(int i=0;i<nbond;i++) {
writeW << i+1 <<" "<< 1 <<" "<< bond[i][0]+1<<" "<<bond[i][1]+1 << endl;
}

writeW << "\n Angles \n"<<endl; 
for(int i=0;i<nangle;i++) writeW << i+1 <<" "<< 1 <<" "<< angle[i][0]+1<<" "<<angle[i][1]+1 <<" "<< angle[i][2]+1<< endl;

writeW.close();

return 0;
}


