#include <cmath>

#include "tools.h"

double sign(double a) { 
  // returns the sign of the argument, or -1 if a=0
  if (a>0) {return 1.0;} else {return -1.0;} 
}

// ****************************************************
// member functions of xyz struct
// ****************************************************

xyz xyz::operator-(xyz b)
{ // subtract vectors
    xyz c;
    c.x = x - b.x;
    c.y = y - b.y;
    c.z = z - b.z;
    return c;
}

xyz xyz::operator+(xyz b)
{ // subtract vectors
    xyz c;
    c.x = x + b.x;
    c.y = y + b.y;
    c.z = z + b.z;
    return c;
}

xyz xyz::operator*(double b)
{ // subtract vectors
    xyz c;
    c.x = x * b;
    c.y = y * b;
    c.z = z * b;
    return c;
}

xyz xyz::operator/(double b)
{ // subtract vectors
    xyz c;
    c.x = x / b;
#include "tools.h"

        c.y = y / b;
    c.z = z / b;
    return c;
}

double xyz::dot(xyz b)
{ // dot product of vectors
    return (x * b.x + y * b.y + z * b.z);
}

xyz xyz::cross(xyz b)
{ // cross product of vectors
    xyz c;
    c.x = y * b.z - z * b.y;
    c.y = z * b.x - x * b.z;
    c.z = x * b.y - y * b.x;
    return c;
}

double xyz::length()
{ // return length of vector
    return sqrt(x * x + y * y + z * z);
}

void xyz::make_unit()
{ // makes it a unit vector
    double l;
    l = length();
    x /= l;
    y /= l;
    z /= l;
}

double line::length()
{ // return length of vector
    return (end-start).length();
}

double det3b3(double matrix[3][3])
{
    return matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1]) - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0]) + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[2][0] * matrix[1][1]);
}

xyz ClampPointToLine(xyz pointToClamp, line lineToClampTo)
{
    xyz clampedPoint;
    double minX, minY, minZ, maxX, maxY, maxZ;
    if (lineToClampTo.start.x <= lineToClampTo.end.x)
    {
        minX = lineToClampTo.start.x;
        maxX = lineToClampTo.end.x;
    }
    else
    {
        minX = lineToClampTo.end.x;
        maxX = lineToClampTo.start.x;
    }
    if (lineToClampTo.start.y <= lineToClampTo.end.y)
    {
        minY = lineToClampTo.start.y;
        maxY = lineToClampTo.end.y;
    }
    else
    {
        minY = lineToClampTo.end.y;
        maxY = lineToClampTo.start.y;
    }
    if (lineToClampTo.start.z <= lineToClampTo.end.z)
    {
        minZ = lineToClampTo.start.z;
        maxZ = lineToClampTo.end.z;
    }
    else
    {
        minZ = lineToClampTo.end.z;
        maxZ = lineToClampTo.start.z;
    }
    clampedPoint.x = (pointToClamp.x < minX) ? minX : (pointToClamp.x > maxX) ? maxX
                                                                              : pointToClamp.x;
    clampedPoint.y = (pointToClamp.y < minY) ? minY : (pointToClamp.y > maxY) ? maxY
                                                                              : pointToClamp.y;
    clampedPoint.z = (pointToClamp.z < minZ) ? minZ : (pointToClamp.z > maxZ) ? maxZ
                                                                              : pointToClamp.z;
    return clampedPoint;
}


double distBetweenLines(line l1, line l2)
{
    xyz a0, a1, b0, b1, n1, n2;
    a0 = l1.start;
    a1 = l1.end;
    b0 = l2.start;
    b1 = l2.end;
    n1 = a1 - a0;
    n2 = b1 - b0;

    double m1 = n1.length();
    double m2 = n2.length();

    n1.make_unit();
    n2.make_unit();

    xyz cross = n1.cross(n2);
    double denom = pow(cross.length(), 2);

    if (denom==0){
        double d0 = n1.dot(b0 - a0);
        double d1 = n1.dot(b1 - a0);

        if ((d0 <= 0) && (0 >= d1)){
            if (abs(d0) < abs(d1))
                return (a0 - b0).length();
            return (a0 - b1).length();
        }
        else if ((d1 <= m1) && (m1 >= d0)){
            if (abs(d0) < abs(d1))
                return (a0 - b0).length();
            return (a1 - b1).length();
        }
        return (((n1 * d0) + a0) - b0).length();
    }

    xyz t = (b0 - a0);
    double matrix1[3][3];
    double matrix2[3][3];

    matrix1[0][0] = t.x;
    matrix1[0][1] = t.y;
    matrix1[0][2] = t.z;
    matrix1[1][0] = n2.x;
    matrix1[1][1] = n2.y;
    matrix1[1][2] = n2.z;
    matrix1[2][0] = cross.x;
    matrix1[2][1] = cross.y;
    matrix1[2][2] = cross.z;

    matrix2[0][0] = t.x;
    matrix2[0][1] = t.y;
    matrix2[0][2] = t.z;
    matrix2[1][0] = n1.x;
    matrix2[1][1] = n1.y;
    matrix2[1][2] = n1.z;
    matrix2[2][0] = cross.x;
    matrix2[2][1] = cross.y;
    matrix2[2][2] = cross.z;

    double detA = det3b3(matrix1);
    double detB = det3b3(matrix2);

    double t0 = detA / denom;
    double t1 = detB / denom;

    xyz pA = a0 + (n1 * t0);
    xyz pB = b0 + (n2 * t1);

    pA = ClampPointToLine(pA, l1);
    pB = ClampPointToLine(pB, l2);
    return (pA - pB).length();
}