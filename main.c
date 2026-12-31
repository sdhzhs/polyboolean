#include <stdio.h>
#include "convex_poly_boolean.h"

int main (int argc, char *argv[])
{
   int i, j, k, npoints;
   real poly1[6][3], poly2[6][3], polyi[24][3];

   for(i=0; i<3; i++)
   {
     poly1[i][2] = 0.0;
     poly2[i][2] = 0.0;
   }

   for(i=0; i<9; i++)
   {
     polyi[i][0] = 0.0;
     polyi[i][1] = 0.0;
     polyi[i][2] = 0.0;
   }

   poly1[0][0] = -1.0;
   poly1[0][1] = 0.0;
   poly1[1][0] = 1.0;
   poly1[1][1] = 0.0;
   poly1[2][0] = 0.0;
   poly1[2][1] = 1.0;

   //intersection and union of two congruent triangles, horizontal movement
   printf("Case: 1\n");
   for(j=-1; j<4; j++)
   {
     printf("Move: %d\n", j);

     poly2[0][0] = -3.0+j*1.0;
     poly2[0][1] = 0.0;
     poly2[1][0] = -1.0+j*1.0;
     poly2[1][1] = 0.0;
     poly2[2][0] = -2.0+j*1.0;
     poly2[2][1] = 1.0;

     PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
   }

   printf("-----------------------------\n");

   //intersection and union of two congruent triangles, vertical movement
   printf("Case: 2\n");
   for(j=0; j<5; j++)
   {
     printf("Move: %d\n", j);

     poly2[0][0] = -1.0;
     poly2[0][1] = -1.0+j*0.5;
     poly2[1][0] = 1.0;
     poly2[1][1] = -1.0+j*0.5;
     poly2[2][0] = 0.0;
     poly2[2][1] = j*0.5;

     PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
   }

   printf("-----------------------------\n");

   //intersection and union of two symmetric triangles, horizontal movement
   printf("Case: 3\n");
   for(j=0; j<3; j++)
   {
     printf("Move: %d\n", j);

     poly2[0][0] = -2.0+j*1.0;
     poly2[0][1] = 1.0;
     poly2[1][0] = -1.0+j*1.0;
     poly2[1][1] = 0.0;
     poly2[2][0] = j*1.0;
     poly2[2][1] = 1.0;

     PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
   }

   printf("-----------------------------\n");

   //intersection and union of two symmetric triangles, vertical movement
   printf("Case: 4\n");
   for(j=0; j<5; j++)
   {
     printf("Move: %d\n", j);

     poly2[0][0] = -1.0;
     poly2[0][1] = j*0.5;
     poly2[1][0] = 0.0;
     poly2[1][1] = -1.0+j*0.5;
     poly2[2][0] = 1.0;
     poly2[2][1] = j*0.5;

     PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
   }

   printf("-----------------------------\n");

   //intersection and union of two colinear different triangles, horizontal movement
   printf("Case: 5\n");
   for(j=0; j<5; j++)
   {
     printf("Move: %d\n", j);

     poly2[0][0] = -3.0+j*1.0;
     poly2[0][1] = 0.0;
     poly2[1][0] = -2.0+j*1.0;
     poly2[1][1] = -1.0;
     poly2[2][0] = -1.0+j*1.0;
     poly2[2][1] = 0.0;
  
     PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
  
     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
  
     PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
  
     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
  
     PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
  
     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
  
     PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
  
     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
   }

   printf("-----------------------------\n");

   //intersection and union of two colinear different triangles, vertical movement
   printf("Case: 6\n");
   for(j=0; j<4; j++)
   {
     printf("Move: %d\n", j);

     poly2[0][0] = -1.0;
     poly2[0][1] = j*0.5;
     poly2[1][0] = 1.0;
     poly2[1][1] = -1.5+j*0.5;
     poly2[2][0] = 1.0;
     poly2[2][1] = j*0.5;
  
     PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
  
     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
  
     PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
  
     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
  
     PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
  
     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
  
     PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
  
     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
   }

   printf("-----------------------------\n");

   //intersection and union of two node-on-edge different triangles, vertical movement
   printf("Case: 7\n");
   for(j=0; j<8; j++)
   {
     printf("Move: %d\n", j);

     poly2[0][0] = -0.4;
     poly2[0][1] = j*0.2;
     poly2[1][0] = 0.0;
     poly2[1][1] = -0.4+j*0.2;
     poly2[2][0] = 0.4;
     poly2[2][1] = j*0.2;
  
     PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
  
     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
  
     PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
  
     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
  
     PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
  
     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
  
     PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
  
     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
   }

   printf("-----------------------------\n");

   //intersection and union of two node-on-edge different triangles, horizontal movement
   printf("Case: 8\n");
   for(j=0; j<5; j++)
   {
     printf("Move: %d\n", j);

     poly2[0][0] = -1.5+j*0.5;
     poly2[0][1] = 0.5;
     poly2[1][0] = -0.5+j*0.5;
     poly2[1][1] = 0.5;
     poly2[2][0] = -1.0+j*0.5;
     poly2[2][1] = 1.5;
  
     PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
  
     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
  
     PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
  
     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
  
     PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
  
     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
  
     PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
  
     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
   }

   printf("-----------------------------\n");

   //intersection and union of two congruent triangles, horizontal movement, opposite points order
   printf("Case: 9\n");
   for(j=-1; j<4; j++)
   {
     printf("Move: %d\n", j);

     poly2[2][0] = -3.0+j*1.0;
     poly2[2][1] = 0.0;
     poly2[1][0] = -1.0+j*1.0;
     poly2[1][1] = 0.0;
     poly2[0][0] = -2.0+j*1.0;
     poly2[0][1] = 1.0;

     PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
   }

   printf("-----------------------------\n");

   //intersection and union of two similar triangles, small sized one horizontal movement
   printf("Case: 10\n");
   for(j=0; j<5; j++)
   {
     printf("Move: %d\n", j);

     poly2[0][0] = -2.0+j*0.8;
     poly2[0][1] = 0.3;
     poly2[1][0] = -1.2+j*0.8;
     poly2[1][1] = 0.3;
     poly2[2][0] = -1.6+j*0.8;
     poly2[2][1] = 0.7;

     PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
   }

   printf("-----------------------------\n");

   //intersection and union of two congruent triangles, horizontal movement, on yoz plane
   printf("Case: 11\n");
   real p0[3] = {-5.0, 0.0, 0.0}, n[3] = {1.0, 0.0, 0.0}, t[3] = {-1.0/sqrt(2.0), 0.0, 1.0/sqrt(2.0)};
   
   for(i=0; i<3; i++)
   {
     PntShadow(p0, n, t, poly1[i], polyi[i]);

     for(j=0; j<3; j++)
       poly1[i][j] = polyi[i][j];
   }

   for(j=-1; j<4; j++)
   {
     printf("Move: %d\n", j);

     poly2[0][0] = -3.0+j*1.0;
     poly2[0][1] = 0.0;
     poly2[1][0] = -1.0+j*1.0;
     poly2[1][1] = 0.0;
     poly2[2][0] = -2.0+j*1.0;
     poly2[2][1] = 1.0;

     for(i=0; i<3; i++)
     {
       poly2[i][2] = 0.0;
     }

     for(i=0; i<3; i++)
     {
       PntShadow(p0, n, t, poly2[i], polyi[i]);

       for(k=0; k<3; k++)
         poly2[i][k] = polyi[i][k];
     }

     PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
   }

   printf("-----------------------------\n");

   for(i=0; i<6; i++)
   {
     poly1[i][2] = 0.0;
   }
   for(i=0; i<4; i++)
   {
     poly2[i][2] = 0.0;
   }

   for(i=0; i<16; i++)
   {
     polyi[i][0] = 0.0;
     polyi[i][1] = 0.0;
     polyi[i][2] = 0.0;
   }

   poly1[0][0] = -0.5;
   poly1[0][1] = 0.5;
   poly1[1][0] = -1.0;
   poly1[1][1] = 0.0;
   poly1[2][0] = -0.5;
   poly1[2][1] = -0.5;
   poly1[3][0] = 0.5;
   poly1[3][1] = -0.5;
   poly1[4][0] = 1.0;
   poly1[4][1] = 0.0;
   poly1[5][0] = 0.5;
   poly1[5][1] = 0.5;

   //intersection and union between one static hexagon and one moving square, vertical movement
   printf("Case: 12\n");
   for(j=0; j<7; j++)
   {
     printf("Move: %d\n", j);

     poly2[0][0] = -1.0;
     poly2[0][1] = -0.5+j*0.5;
     poly2[1][0] = -1.0;
     poly2[1][1] = -2.5+j*0.5;
     poly2[2][0] = 1.0;
     poly2[2][1] = -2.5+j*0.5;
     poly2[3][0] = 1.0;
     poly2[3][1] = -0.5+j*0.5;

     PolyIntersect(poly1, poly2, polyi, 6, 4, &npoints);
     
     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyIntersect(poly2, poly1, polyi, 4, 6, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly1, poly2, polyi, 6, 4, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly2, poly1, polyi, 4, 6, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
   }

   printf("-----------------------------\n");

   //intersection and union between one static hexagon and one moving square, horizontal movement
   printf("Case: 13\n");
   for(j=0; j<9; j++)
   {
     printf("Move: %d\n", j);

     poly2[0][0] = -3.0+j*0.5;
     poly2[0][1] = 1.0;
     poly2[1][0] = -3.0+j*0.5;
     poly2[1][1] = -1.0;
     poly2[2][0] = -1.0+j*0.5;
     poly2[2][1] = -1.0;
     poly2[3][0] = -1.0+j*0.5;
     poly2[3][1] = 1.0;

     PolyIntersect(poly1, poly2, polyi, 6, 4, &npoints);
     
     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyIntersect(poly2, poly1, polyi, 4, 6, &npoints);

     printf("Points of intersected polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Intersected polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly1, poly2, polyi, 6, 4, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }

     PolyMerge(poly2, poly1, polyi, 4, 6, &npoints);

     printf("Points of merged polygon: %d\n", npoints);
     for(i=0; i<npoints; i++)
     {
       printf("Merged polygon: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
     }
   }


   //Case 14: Two polygons touching at a single vertex
   printf("Case: 14 - Touching at Single Vertex\n");
   
   poly1[0][0] = -1.0;
   poly1[0][1] = 0.0;
   poly1[0][2] = 0.0;
   poly1[1][0] = 1.0;
   poly1[1][1] = 0.0;
   poly1[1][2] = 0.0;
   poly1[2][0] = 0.0;
   poly1[2][1] = 1.5;
   poly1[2][2] = 0.0;

   poly2[0][0] = 0.0;
   poly2[0][1] = 1.5;
   poly2[0][2] = 0.0;
   poly2[1][0] = 1.0;
   poly2[1][1] = 1.5;
   poly2[1][2] = 0.0;
   poly2[2][0] = 0.5;
   poly2[2][1] = 2.5;
   poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 15: Two polygons sharing an edge
   printf("Case: 15 - Sharing an Edge\n");
   
   poly1[0][0] = -1.0;
   poly1[0][1] = -1.0;
   poly1[0][2] = 0.0;
   poly1[1][0] = 1.0;
   poly1[1][1] = -1.0;
   poly1[1][2] = 0.0;
   poly1[2][0] = 0.0;
   poly1[2][1] = 1.0;
   poly1[2][2] = 0.0;

   poly2[0][0] = -1.0;
   poly2[0][1] = -1.0;
   poly2[0][2] = 0.0;
   poly2[1][0] = 1.0;
   poly2[1][1] = -1.0;
   poly2[1][2] = 0.0;
   poly2[2][0] = 0.0;
   poly2[2][1] = -2.0;
   poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }


   //Case 16: Two identical polygons (coincident)
   printf("Case: 16 - Identical/Coincident Polygons\n");
   
   poly1[0][0] = -1.0;
   poly1[0][1] = -1.0;
   poly1[0][2] = 0.0;
   poly1[1][0] = 1.0;
   poly1[1][1] = -1.0;
   poly1[1][2] = 0.0;
   poly1[2][0] = 0.0;
   poly1[2][1] = 1.0;
   poly1[2][2] = 0.0;

   poly2[0][0] = -1.0;
   poly2[0][1] = -1.0;
   poly2[0][2] = 0.0;
   poly2[1][0] = 1.0;
   poly2[1][1] = -1.0;
   poly2[1][2] = 0.0;
   poly2[2][0] = 0.0;
   poly2[2][1] = 1.0;
   poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }


   //Case 17: Vertex of one polygon on edge interior of another
   printf("Case: 17 - Vertex on Edge Interior\n");
   
   poly1[0][0] = -3.0;
   poly1[0][1] = -1.0;
   poly1[0][2] = 0.0;
   poly1[1][0] = 3.0;
   poly1[1][1] = -1.0;
   poly1[1][2] = 0.0;
   poly1[2][0] = 0.0;
   poly1[2][1] = 2.0;
   poly1[2][2] = 0.0;

   poly2[0][0] = 0.0;
   poly2[0][1] = -1.0;
   poly2[0][2] = 0.0;
   poly2[1][0] = 1.5;
   poly2[1][1] = 0.5;
   poly2[1][2] = 0.0;
   poly2[2][0] = -1.5;
   poly2[2][1] = 0.5;
   poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 18: Partial collinear edge overlap
   printf("Case: 18 - Partial Collinear Edge Overlap\n");
   
   poly1[0][0] = -2.0;
   poly1[0][1] = -1.0;
   poly1[0][2] = 0.0;
   poly1[1][0] = 2.0;
   poly1[1][1] = -1.0;
   poly1[1][2] = 0.0;
   poly1[2][0] = 0.0;
   poly1[2][1] = 2.0;
   poly1[2][2] = 0.0;

   poly2[0][0] = -1.0;
   poly2[0][1] = -1.0;
   poly2[0][2] = 0.0;
   poly2[1][0] = 3.0;
   poly2[1][1] = -1.0;
   poly2[1][2] = 0.0;
   poly2[2][0] = 1.0;
   poly2[2][1] = 2.0;
   poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 19: Multiple vertices on edges - triangle and quadrilateral
   printf("Case: 19 - Multiple Vertices on Edges (Triangle-Quadrilateral)\n");
   
   poly1[0][0] = -1.5;
   poly1[0][1] = -1.0;
   poly1[0][2] = 0.0;
   poly1[1][0] = 1.5;
   poly1[1][1] = -1.0;
   poly1[1][2] = 0.0;
   poly1[2][0] = 0.0;
   poly1[2][1] = 1.5;
   poly1[2][2] = 0.0;

   poly2[0][0] = -1.0;
   poly2[0][1] = -0.5;
   poly2[0][2] = 0.0;
   poly2[1][0] = 1.0;
   poly2[1][1] = -0.5;
   poly2[1][2] = 0.0;
   poly2[2][0] = 1.0;
   poly2[2][1] = 0.8;
   poly2[2][2] = 0.0;
   poly2[3][0] = -1.0;
   poly2[3][1] = 0.8;
   poly2[3][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 4, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 4, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 4, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 4, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }


   //Case 20: Two Quadrilaterals with spiral crossing pattern
   printf("Case: 20 - Two Quadrilaterals Spiral Pattern\n");
   
   poly1[0][0] = -1.0;
   poly1[0][1] = -1.5;
   poly1[0][2] = 0.0;
   poly1[1][0] = 1.5;
   poly1[1][1] = -0.5;
   poly1[1][2] = 0.0;
   poly1[2][0] = 1.0;
   poly1[2][1] = 1.5;
   poly1[2][2] = 0.0;
   poly1[3][0] = -1.5;
   poly1[3][1] = 0.5;
   poly1[3][2] = 0.0;

   poly2[0][0] = -1.5;
   poly2[0][1] = -0.5;
   poly2[0][2] = 0.0;
   poly2[1][0] = 1.0;
   poly2[1][1] = -1.0;
   poly2[1][2] = 0.0;
   poly2[2][0] = 1.5;
   poly2[2][1] = 1.0;
   poly2[2][2] = 0.0;
   poly2[3][0] = -0.5;
   poly2[3][1] = 1.5;
   poly2[3][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 4, 4, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 4, 4, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 4, 4, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 4, 4, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 21: Hexagon-Triangle with vertex on edge and deep overlap
   printf("Case: 21 - Hexagon-Triangle Overlapping with Edge Contact\n");
   
   poly1[0][0] = -1.5;
   poly1[0][1] = -1.0;
   poly1[0][2] = 0.0;
   poly1[1][0] = 1.5;
   poly1[1][1] = -1.0;
   poly1[1][2] = 0.0;
   poly1[2][0] = 2.0;
   poly1[2][1] = 0.5;
   poly1[2][2] = 0.0;
   poly1[3][0] = 1.0;
   poly1[3][1] = 1.5;
   poly1[3][2] = 0.0;
   poly1[4][0] = -1.0;
   poly1[4][1] = 1.5;
   poly1[4][2] = 0.0;
   poly1[5][0] = -2.0;
   poly1[5][1] = 0.5;
   poly1[5][2] = 0.0;

   poly2[0][0] = -1.0;
   poly2[0][1] = -0.5;
   poly2[0][2] = 0.0;
   poly2[1][0] = 1.5;
   poly2[1][1] = 0.5;
   poly2[1][2] = 0.0;
   poly2[2][0] = -0.25;
   poly2[2][1] = 1.5;
   poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 6, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 6, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 6, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 6, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 22: Two edges crossing at interior points (edge-to-edge X pattern)
   printf("Case: 22 - Two Edges Crossing at Interior Points\n");
   
   poly1[0][0] = -1.0;
   poly1[0][1] = -1.0;
   poly1[0][2] = 0.0;
   poly1[1][0] = 2.0;
   poly1[1][1] = 1.0;
   poly1[1][2] = 0.0;
   poly1[2][0] = 0.0;
   poly1[2][1] = 2.0;
   poly1[2][2] = 0.0;

   poly2[0][0] = 0.0;
   poly2[0][1] = -1.0;
   poly2[0][2] = 0.0;
   poly2[1][0] = 1.5;
   poly2[1][1] = 0.5;
   poly2[1][2] = 0.0;
   poly2[2][0] = 0.0;
   poly2[2][1] = 1.5;
   poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 23: Inner polygon with one edge tangent to outer polygon boundary
   printf("Case: 23 - Inner Polygon with Edge Tangent to Boundary\n");
   
   poly1[0][0] = -2.0;
   poly1[0][1] = -2.0;
   poly1[0][2] = 0.0;
   poly1[1][0] = 2.0;
   poly1[1][1] = -2.0;
   poly1[1][2] = 0.0;
   poly1[2][0] = 2.0;
   poly1[2][1] = 2.0;
   poly1[2][2] = 0.0;
   poly1[3][0] = -2.0;
   poly1[3][1] = 2.0;
   poly1[3][2] = 0.0;

   poly2[0][0] = -1.0;
   poly2[0][1] = 0.0;
   poly2[0][2] = 0.0;
   poly2[1][0] = 1.0;
   poly2[1][1] = 0.0;
   poly2[1][2] = 0.0;
   poly2[2][0] = 0.0;
   poly2[2][1] = 1.0;
   poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 4, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 4, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 4, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 4, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 24: Partial collinear edge overlap with one vertex inside
   printf("Case: 24 - Collinear Edge Overlap with Vertex Inside\n");
   
   poly1[0][0] = -1.5;
   poly1[0][1] = 0.0;
   poly1[0][2] = 0.0;
   poly1[1][0] = 1.5;
   poly1[1][1] = 0.0;
   poly1[1][2] = 0.0;
   poly1[2][0] = 0.0;
   poly1[2][1] = 1.5;
   poly1[2][2] = 0.0;

   poly2[0][0] = -0.5;
   poly2[0][1] = 0.0;
   poly2[0][2] = 0.0;
   poly2[1][0] = 2.0;
   poly2[1][1] = 0.0;
   poly2[1][2] = 0.0;
   poly2[2][0] = 0.5;
   poly2[2][1] = 1.0;
   poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 25: Quadrilateral-Triangle T-junction (vertex on edge creating T pattern)
   printf("Case: 25 - T-Junction with Vertex on Edge\n");
   
   poly1[0][0] = -1.5;
   poly1[0][1] = -1.0;
   poly1[0][2] = 0.0;
   poly1[1][0] = 1.5;
   poly1[1][1] = -1.0;
   poly1[1][2] = 0.0;
   poly1[2][0] = 1.5;
   poly1[2][1] = 1.5;
   poly1[2][2] = 0.0;
   poly1[3][0] = -1.5;
   poly1[3][1] = 1.5;
   poly1[3][2] = 0.0;

   poly2[0][0] = 0.0;
   poly2[0][1] = -1.0;
   poly2[0][2] = 0.0;
   poly2[1][0] = 1.0;
   poly2[1][1] = 0.5;
   poly2[1][2] = 0.0;
   poly2[2][0] = -1.0;
   poly2[2][1] = 0.5;
   poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 4, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 4, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 4, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 4, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   // Case 26: Two triangles sharing two vertices on the same edge (shared edge,
   // poly2 apex lies exactly ON an edge interior of poly1).
   // Exercises: vertex-on-edge path in Isinner/OnPolyNodes when THREE consecutive
   // degenerate touches occur along one sweep (the shared edge + apex on edge).
   printf("Case: 26 - Shared Edge With Apex on Opposite Edge\n");

   poly1[0][0] = -2.0; poly1[0][1] = 0.0; poly1[0][2] = 0.0;
   poly1[1][0] =  2.0; poly1[1][1] = 0.0; poly1[1][2] = 0.0;
   poly1[2][0] =  0.0; poly1[2][1] = 2.0; poly1[2][2] = 0.0;

   // poly2 shares the base edge of poly1 exactly, and its apex sits at the
   // midpoint of poly1's right edge: (1.0, 1.0, 0.0).
   poly2[0][0] = -2.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] =  2.0; poly2[1][1] = 0.0; poly2[1][2] = 0.0;
   poly2[2][0] =  1.0; poly2[2][1] = 1.0; poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);

   PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);

   PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);

   PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);

   printf("-----------------------------\n");

   // Case 27: Two polygons on a tilted 3D plane (not z=0).
   // All vertices have distinct x, y, z with a non-axis-aligned normal.
   // Both polys lie on the plane x + y + z = 3.
   printf("Case: 27 - Two Polys on Tilted 3D Plane\n");

   // Poly 1 on plane x+y+z=3, CCW when viewed from (1,1,1) direction.
   poly1[0][0] = 3.0; poly1[0][1] = 0.0; poly1[0][2] = 0.0;
   poly1[1][0] = 0.0; poly1[1][1] = 3.0; poly1[1][2] = 0.0;
   poly1[2][0] = 0.0; poly1[2][1] = 0.0; poly1[2][2] = 3.0;

   // Poly 2 on the same plane, overlapping poly1 partially.
   poly2[0][0] = 1.5; poly2[0][1] = 1.5; poly2[0][2] = 0.0;
   poly2[1][0] = 0.0; poly2[1][1] = 1.5; poly2[1][2] = 1.5;
   poly2[2][0] = 0.0; poly2[2][1] = 0.0; poly2[2][2] = 3.0;
   poly2[3][0] = 1.5; poly2[3][1] = 0.0; poly2[3][2] = 1.5;

   PolyIntersect(poly1, poly2, polyi, 3, 4, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);

   PolyIntersect(poly2, poly1, polyi, 4, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);

   PolyMerge(poly1, poly2, polyi, 3, 4, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);

   PolyMerge(poly2, poly1, polyi, 4, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);

   printf("-----------------------------\n");

   //Case 28: Inner polygon completely inside outer polygon sharing one vertex
   //(no edge intersections and all other inner vertices strictly inside)
   printf("Case: 28 - Inner Polygon Inside Outer Sharing Single Vertex\n");

   poly1[0][0] = -2.0; poly1[0][1] = 0.0; poly1[0][2] = 0.0;
   poly1[1][0] =  2.0; poly1[1][1] = 0.0; poly1[1][2] = 0.0;
   poly1[2][0] =  0.0; poly1[2][1] = 3.0; poly1[2][2] = 0.0;

   poly2[0][0] =  0.0; poly2[0][1] = 3.0; poly2[0][2] = 0.0;
   poly2[1][0] = -1.0; poly2[1][1] = 1.0; poly2[1][2] = 0.0;
   poly2[2][0] =  1.0; poly2[2][1] = 1.0; poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 29: Exterior partial collinear edge contact sharing one endpoint vertex
   //(disjoint interiors on opposite sides of the shared edge segment)
   printf("Case: 29 - Exterior Partial Collinear Edge Sharing One Vertex\n");

   poly1[0][0] = 0.0; poly1[0][1] =  0.0; poly1[0][2] = 0.0;
   poly1[1][0] = 0.5; poly1[1][1] = -1.0; poly1[1][2] = 0.0;
   poly1[2][0] = 1.0; poly1[2][1] =  0.0; poly1[2][2] = 0.0;

   poly2[0][0] = 0.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] = 2.0; poly2[1][1] = 0.0; poly2[1][2] = 0.0;
   poly2[2][0] = 2.0; poly2[2][1] = 2.0; poly2[2][2] = 0.0;
   poly2[3][0] = 0.0; poly2[3][1] = 2.0; poly2[3][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 4, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 4, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 4, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 4, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 30: Exterior vertex-on-edge-interior tangent touch with acute angle
   //(poly2 touches poly1 edge interior at a single vertex from outside, tilted
   //so DotProduct(v0, v1) > 0)
   printf("Case: 30 - Exterior Vertex-on-Edge Tangent Touch (Acute Angle)\n");

   poly1[0][0] =  2.0; poly1[0][1] =  1.0; poly1[0][2] = 0.0;
   poly1[1][0] = -2.0; poly1[1][1] = -1.0; poly1[1][2] = 0.0;
   poly1[2][0] =  1.0; poly1[2][1] = -2.0; poly1[2][2] = 0.0;

   poly2[0][0] =  0.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] =  1.0; poly2[1][1] = 3.0; poly2[1][2] = 0.0;
   poly2[2][0] = -1.0; poly2[2][1] = 3.0; poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 31: Exterior partial collinear edge contact sharing the right-hand
   //endpoint vertex (incoming edge of poly2 is collinear with outgoing edge of poly1)
   printf("Case: 31 - Exterior Partial Collinear Edge Sharing End Vertex\n");

   poly1[0][0] = 2.0; poly1[0][1] =  0.0; poly1[0][2] = 0.0;
   poly1[1][0] = 1.0; poly1[1][1] =  0.0; poly1[1][2] = 0.0;
   poly1[2][0] = 1.5; poly1[2][1] = -1.0; poly1[2][2] = 0.0;

   poly2[0][0] = 0.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] = 2.0; poly2[1][1] = 0.0; poly2[1][2] = 0.0;
   poly2[2][0] = 2.0; poly2[2][1] = 2.0; poly2[2][2] = 0.0;
   poly2[3][0] = 0.0; poly2[3][1] = 2.0; poly2[3][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 4, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 4, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 4, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 4, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 32: Edge of poly1 passes through two non-adjacent vertices of poly2
   //(exercises l == MAX_INTERSECTIONS == 4 deduplication in BuildBooleanTopo)
   printf("Case: 32 - Edge Passing Through Two Vertices (Diagonal Hit)\n");

   poly1[0][0] = -1.0; poly1[0][1] = -1.0; poly1[0][2] = 0.0;
   poly1[1][0] =  3.0; poly1[1][1] =  3.0; poly1[1][2] = 0.0;
   poly1[2][0] =  0.0; poly1[2][1] =  3.0; poly1[2][2] = 0.0;

   poly2[0][0] =  0.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] =  2.0; poly2[1][1] = 0.0; poly2[1][2] = 0.0;
   poly2[2][0] =  3.0; poly2[2][1] = 1.0; poly2[2][2] = 0.0;
   poly2[3][0] =  2.0; poly2[3][1] = 2.0; poly2[3][2] = 0.0;
   poly2[4][0] =  0.0; poly2[4][1] = 2.0; poly2[4][2] = 0.0;
   poly2[5][0] = -1.0; poly2[5][1] = 1.0; poly2[5][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 6, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 6, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 6, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 6, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 33: Alternating inside/outside vertices (innerflags = {1, 0, 1, 0})
   //(two disjoint boundary arcs enter and exit poly2)
   printf("Case: 33 - Alternating Inside-Outside Vertices\n");

   poly1[0][0] =  2.0; poly1[0][1] = 0.5; poly1[0][2] = 0.0;
   poly1[1][0] =  4.5; poly1[1][1] = 2.0; poly1[1][2] = 0.0;
   poly1[2][0] =  2.0; poly1[2][1] = 3.5; poly1[2][2] = 0.0;
   poly1[3][0] = -0.5; poly1[3][1] = 2.0; poly1[3][2] = 0.0;

   poly2[0][0] = 0.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] = 4.0; poly2[1][1] = 0.0; poly2[1][2] = 0.0;
   poly2[2][0] = 4.0; poly2[2][1] = 4.0; poly2[2][2] = 0.0;
   poly2[3][0] = 0.0; poly2[3][1] = 4.0; poly2[3][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 4, 4, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 4, 4, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 4, 4, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 4, 4, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 34: Two quads sharing two non-adjacent (diagonal) vertices
   //(each polygon has one vertex outside the other on opposite sides)
   printf("Case: 34 - Sharing Two Non-Adjacent (Diagonal) Vertices\n");

   poly1[0][0] = 0.0; poly1[0][1] =  0.0; poly1[0][2] = 0.0;
   poly1[1][0] = 3.0; poly1[1][1] = -1.0; poly1[1][2] = 0.0;
   poly1[2][0] = 2.0; poly1[2][1] =  2.0; poly1[2][2] = 0.0;
   poly1[3][0] = 0.5; poly1[3][1] =  1.5; poly1[3][2] = 0.0;

   poly2[0][0] = 0.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] = 2.0; poly2[1][1] = 0.0; poly2[1][2] = 0.0;
   poly2[2][0] = 2.0; poly2[2][1] = 2.0; poly2[2][2] = 0.0;
   poly2[3][0] = 0.0; poly2[3][1] = 2.0; poly2[3][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 4, 4, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 4, 4, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 4, 4, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 4, 4, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 35: Inner polygon completely inside outer with one full edge strictly
   //inside an edge of outer polygon (0 shared vertices, 2 edge-interior vertices)
   printf("Case: 35 - Inner Polygon With Full Sub-Edge on Outer Edge\n");

   poly1[0][0] = -1.0; poly1[0][1] = 0.0; poly1[0][2] = 0.0;
   poly1[1][0] =  1.0; poly1[1][1] = 0.0; poly1[1][2] = 0.0;
   poly1[2][0] =  0.0; poly1[2][1] = 2.0; poly1[2][2] = 0.0;

   poly2[0][0] = -2.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] =  2.0; poly2[1][1] = 0.0; poly2[1][2] = 0.0;
   poly2[2][0] =  2.0; poly2[2][1] = 3.0; poly2[2][2] = 0.0;
   poly2[3][0] = -2.0; poly2[3][1] = 3.0; poly2[3][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 4, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 4, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 4, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 4, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 36: Edge-interior vertex acting as entry pivot from outside
   printf("Case: 36 - Edge-Interior Vertex as Outside-to-Inside Pivot\n");

   poly1[0][0] =  1.0; poly1[0][1] =  0.0; poly1[0][2] = 0.0;
   poly1[1][0] =  1.0; poly1[1][1] =  1.0; poly1[1][2] = 0.0;
   poly1[2][0] = -1.0; poly1[2][1] =  1.0; poly1[2][2] = 0.0;
   poly1[3][0] =  0.0; poly1[3][1] = -1.0; poly1[3][2] = 0.0;

   poly2[0][0] = 0.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] = 2.0; poly2[1][1] = 0.0; poly2[1][2] = 0.0;
   poly2[2][0] = 2.0; poly2[2][1] = 2.0; poly2[2][2] = 0.0;
   poly2[3][0] = 0.0; poly2[3][1] = 2.0; poly2[3][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 4, 4, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 4, 4, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 4, 4, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 4, 4, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 37: Collinear edge crossing poly2 corner before edge-interior pivot
   printf("Case: 37 - Collinear Edge Crossing Corner Into Edge-Interior Pivot\n");

   poly1[0][0] = -2.0; poly1[0][1] = 0.0; poly1[0][2] = 0.0;
   poly1[1][0] =  1.0; poly1[1][1] = 0.0; poly1[1][2] = 0.0;
   poly1[2][0] =  1.5; poly1[2][1] = 1.0; poly1[2][2] = 0.0;
   poly1[3][0] =  0.0; poly1[3][1] = 3.0; poly1[3][2] = 0.0;

   poly2[0][0] = 0.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] = 2.0; poly2[1][1] = 0.0; poly2[1][2] = 0.0;
   poly2[2][0] = 2.0; poly2[2][1] = 2.0; poly2[2][2] = 0.0;
   poly2[3][0] = 0.0; poly2[3][1] = 2.0; poly2[3][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 4, 4, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 4, 4, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 4, 4, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 4, 4, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 38: Edge crossing one vertex and one interior edge of poly2
   //(exercises l == MAX_INTERSECTIONS - 1 == 3 with pinsec[0] == pinsec[1])
   printf("Case: 38 - Edge Crossing Vertex and Interior Edge (l == 3)\n");

   poly1[0][0] =  2.5; poly1[0][1] = -1.0; poly1[0][2] = 0.0;
   poly1[1][0] =  0.5; poly1[1][1] =  3.0; poly1[1][2] = 0.0;
   poly1[2][0] = -1.0; poly1[2][1] =  1.0; poly1[2][2] = 0.0;

   poly2[0][0] = 0.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] = 2.0; poly2[1][1] = 0.0; poly2[1][2] = 0.0;
   poly2[2][0] = 2.0; poly2[2][1] = 2.0; poly2[2][2] = 0.0;
   poly2[3][0] = 0.0; poly2[3][1] = 2.0; poly2[3][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 4, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 4, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 4, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 4, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 39: Exterior partial collinear edge overlap with no shared vertices
   //(disjoint interiors on opposite sides of collinear line, staggered endpoints)
   printf("Case: 39 - Exterior Partial Collinear Edge With Disjoint Vertices\n");

   poly1[0][0] = 0.0; poly1[0][1] = 0.0; poly1[0][2] = 0.0;
   poly1[1][0] = 2.0; poly1[1][1] = 0.0; poly1[1][2] = 0.0;
   poly1[2][0] = 1.0; poly1[2][1] = 2.0; poly1[2][2] = 0.0;

   poly2[0][0] = 1.0; poly2[0][1] =  0.0; poly2[0][2] = 0.0;
   poly2[1][0] = 2.0; poly2[1][1] = -1.0; poly2[1][2] = 0.0;
   poly2[2][0] = 3.0; poly2[2][1] =  0.0; poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 40: Tilted 3D plane polygons with opposite winding orders and
   //interior/crossing vertices (on plane x + y + z = 4)
   printf("Case: 40 - Tilted 3D Polygons With Opposite Winding Order\n");

   poly1[0][0] = 4.0; poly1[0][1] = 0.0; poly1[0][2] = 0.0;
   poly1[1][0] = 0.0; poly1[1][1] = 4.0; poly1[1][2] = 0.0;
   poly1[2][0] = 0.0; poly1[2][1] = 0.0; poly1[2][2] = 4.0;

   poly2[0][0] =  2.0; poly2[0][1] =  1.0; poly2[0][2] = 1.0;
   poly2[1][0] =  3.0; poly2[1][1] = -1.0; poly2[1][2] = 2.0;
   poly2[2][0] = -1.0; poly2[2][1] =  3.0; poly2[2][2] = 2.0;

   PolyIntersect(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   // Restore CW order for poly2 so PolyMerge also exercises 3D winding reversal
   poly2[0][0] =  2.0; poly2[0][1] =  1.0; poly2[0][2] = 1.0;
   poly2[1][0] =  3.0; poly2[1][1] = -1.0; poly2[1][2] = 2.0;
   poly2[2][0] = -1.0; poly2[2][1] =  3.0; poly2[2][2] = 2.0;

   PolyMerge(poly1, poly2, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 3, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 41: Two hexagons where a (0->0, insecflags==1, sp==0) hit precedes a
   //(0->0, insecflags==2) edge
   printf("Case: 41 - Stale insecflag After (0->0, insec=1, sp==0) Before (0->0, insec=2)\n");

   poly1[0][0] = 1.0; poly1[0][1] = 1.0; poly1[0][2] = 0.0;
   poly1[1][0] = 2.0; poly1[1][1] = 1.0; poly1[1][2] = 0.0;
   poly1[2][0] = 3.0; poly1[2][1] = 2.0; poly1[2][2] = 0.0;
   poly1[3][0] = 3.0; poly1[3][1] = 4.0; poly1[3][2] = 0.0;
   poly1[4][0] = 2.0; poly1[4][1] = 4.0; poly1[4][2] = 0.0;
   poly1[5][0] = 1.0; poly1[5][1] = 3.0; poly1[5][2] = 0.0;

   poly2[0][0] = 0.0; poly2[0][1] = 1.0; poly2[0][2] = 0.0;
   poly2[1][0] = 1.0; poly2[1][1] = 0.0; poly2[1][2] = 0.0;
   poly2[2][0] = 2.0; poly2[2][1] = 0.0; poly2[2][2] = 0.0;
   poly2[3][0] = 3.0; poly2[3][1] = 1.0; poly2[3][2] = 0.0;
   poly2[4][0] = 3.0; poly2[4][1] = 3.0; poly2[4][2] = 0.0;
   poly2[5][0] = 0.0; poly2[5][1] = 3.0; poly2[5][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 6, 6, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 6, 6, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 6, 6, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 6, 6, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 42: Wrap-around PolySlice at n=0 (0->0, insecflags==2) followed by
   //n=4 (0->0, insecflags==1, tp==0) ending at the same edge-interior vertex
   //poly1[0]
   printf("Case: 42 - Wrap-Around (0->0, insec=2) Followed by (0->0, insec=1, tp==0)\n");

   poly1[0][0] = 1.0; poly1[0][1] = 1.0; poly1[0][2] = 0.0;
   poly1[1][0] = 2.0; poly1[1][1] = 0.0; poly1[1][2] = 0.0;
   poly1[2][0] = 3.0; poly1[2][1] = 4.0; poly1[2][2] = 0.0;
   poly1[3][0] = 0.0; poly1[3][1] = 4.0; poly1[3][2] = 0.0;
   poly1[4][0] = 0.0; poly1[4][1] = 3.0; poly1[4][2] = 0.0;

   poly2[0][0] = 1.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] = 2.0; poly2[1][1] = 2.0; poly2[1][2] = 0.0;
   poly2[2][0] = 1.0; poly2[2][1] = 2.0; poly2[2][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 5, 3, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 3, 5, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 5, 3, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 3, 5, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 43: Wrap-around PolySlice at n=0 (0->0, insecflags==2) followed by
   //n=3 (0->0, insecflags==1, sp==0) collinear-edge contact at (2,0)
   printf("Case: 43 - Wrap-Around (0->0, insec=2) Followed by (0->0, insec=1, sp==0)\n");

   poly1[0][0] = 1.0; poly1[0][1] = 1.0; poly1[0][2] = 0.0;
   poly1[1][0] = 2.0; poly1[1][1] = 0.0; poly1[1][2] = 0.0;
   poly1[2][0] = 4.0; poly1[2][1] = 0.0; poly1[2][2] = 0.0;
   poly1[3][0] = 3.0; poly1[3][1] = 1.0; poly1[3][2] = 0.0;
   poly1[4][0] = 1.0; poly1[4][1] = 2.0; poly1[4][2] = 0.0;

   poly2[0][0] = 3.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] = 4.0; poly2[1][1] = 1.0; poly2[1][2] = 0.0;
   poly2[2][0] = 1.0; poly2[2][1] = 3.0; poly2[2][2] = 0.0;
   poly2[3][0] = 0.0; poly2[3][1] = 0.0; poly2[3][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 5, 4, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 4, 5, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 5, 4, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 4, 5, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 44: Edge 0 (0->0, insecflags==2) triggers backward search skipping
   //edge 3 (0->0, insec==0) and landing on edge 2 (1->0, insec==0) at shared
   //vertex (2,2) (covers PolyIntersect lines 266-267)
   printf("Case: 44 - (0->0, insec=2) Backward Search to Shared Vertex (1->0, insec=0)\n");

   poly1[0][0] = -1.0; poly1[0][1] = 0.5; poly1[0][2] = 0.0;
   poly1[1][0] =  3.0; poly1[1][1] = 0.5; poly1[1][2] = 0.0;
   poly1[2][0] =  2.0; poly1[2][1] = 2.0; poly1[2][2] = 0.0;
   poly1[3][0] = -0.5; poly1[3][1] = 2.5; poly1[3][2] = 0.0;

   poly2[0][0] = 0.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] = 2.0; poly2[1][1] = 0.0; poly2[1][2] = 0.0;
   poly2[2][0] = 2.0; poly2[2][1] = 2.0; poly2[2][2] = 0.0;
   poly2[3][0] = 0.0; poly2[3][1] = 2.0; poly2[3][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 4, 4, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 4, 4, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 4, 4, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 4, 4, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   printf("-----------------------------\n");

   //Case 45: Edge 0 (0->0, insecflags==1, tp==0) triggers backward search
   //skipping edge 3 (0->0, insec==0) and landing on edge 2 (1->0, insec==0) at
   //shared vertex (0,2) (covers PolyIntersect lines 333-334)
   printf("Case: 45 - (0->0, insec=1) Backward Search to Shared Vertex (1->0, insec=0)\n");

   poly1[0][0] =  0.0; poly1[0][1] = -1.0; poly1[0][2] = 0.0;
   poly1[1][0] =  1.0; poly1[1][1] =  0.0; poly1[1][2] = 0.0;
   poly1[2][0] =  0.0; poly1[2][1] =  2.0; poly1[2][2] = 0.0;
   poly1[3][0] = -1.0; poly1[3][1] =  1.0; poly1[3][2] = 0.0;

   poly2[0][0] = 0.0; poly2[0][1] = 0.0; poly2[0][2] = 0.0;
   poly2[1][0] = 2.0; poly2[1][1] = 0.0; poly2[1][2] = 0.0;
   poly2[2][0] = 2.0; poly2[2][1] = 2.0; poly2[2][2] = 0.0;
   poly2[3][0] = 0.0; poly2[3][1] = 2.0; poly2[3][2] = 0.0;

   PolyIntersect(poly1, poly2, polyi, 4, 4, &npoints);
   printf("Intersection (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyIntersect(poly2, poly1, polyi, 4, 4, &npoints);
   printf("Intersection (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly1, poly2, polyi, 4, 4, &npoints);
   printf("Merged polygon (poly1, poly2) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   PolyMerge(poly2, poly1, polyi, 4, 4, &npoints);
   printf("Merged polygon (poly2, poly1) points: %d\n", npoints);
   for(i=0; i<npoints; i++)
   {
     printf("Point: %le, %le, %le\n", polyi[i][0], polyi[i][1], polyi[i][2]);
   }

   return 0;
}