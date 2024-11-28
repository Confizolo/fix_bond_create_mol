// header file containing function and structures for
// analising dump files with ellipsoids

#ifndef TOOLS_H
#define TOOLS_H

struct xyz
{
    // a data structure which is a 3-vector
    double x, y, z;
    xyz operator-(xyz);
    xyz operator+(xyz);
    xyz operator*(double);
    xyz operator/(double);
    double dot(xyz);
    xyz cross(xyz);
    double length();
    void make_unit();
};

struct line
{
    // a data structure which is a 3-vector
    xyz start, end;

    double length();
};

double sign(double);
double distBetweenLines(line, line);
double det3b3(double matrix[3][3]);
xyz ClampPointToLine(xyz, line);

#endif
