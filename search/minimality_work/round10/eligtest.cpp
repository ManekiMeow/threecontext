#include <bits/stdc++.h>
#include "elig.h"
using namespace std; int main(){string l;while(getline(cin,l)){istringstream s(l);Elig e;for(int v=0;v<30;v++)for(int x=0;x<3;x++)s>>e.n[v][x];int a=10;while(e.alpha(a+1))a++;printf("%d %d %d %d %d %d %d\n",e.why(),(int)(e.matching(0,1)&&e.matching(0,2)&&e.matching(1,2)),(int)(e.connected(0,1)&&e.connected(0,2)&&e.connected(1,2)),(int)e.paths(),a,0,0);}}
