// Complete block-count census, not a classification of realizable graphs.
// Compile: c++ -O3 -std=c++17 search/c5_double_census.cpp -o /tmp/c5-census
// Run: /tmp/c5-census > /tmp/c5-quotients.txt
// Rows use PAIRS from event30_c5_phases.py. Counts go to stderr.
#include <algorithm>
#include <array>
#include <iostream>
#include <vector>
using namespace std;
using Row = array<int,12>;
struct Rat { long long n,d; };
Rat upper(int q,int r) {
    if(q<1 || r<1 || q+r>10) return {0,1};
    if(q<r) swap(q,r);
    int a=q-1,b=r-1;
    if(a<=3) return {1,9};
    if(2*b<=9-a) return {a*(9-a),9*(9+3*a)};
    int c=9-a-b;
    return {a*b*c,9*(a*b+a*c+b*c)};
}
bool context(int q,int r,int s,int t) {
    Rat a=upper(q,r),b=upper(s,t);
    return 45*a.n>4*a.d && 45*b.n>4*b.d &&
        5*(a.n*b.d+b.n*a.d)>a.d*b.d;
}
struct Block { array<int,4> x; array<int,2> row,col; int regular; };
int main() {
    vector<Block> blocks;
    for(int a=0;a<=5;a++) for(int b=0;b<=5;b++)
    for(int c=0;c<=5;c++) for(int d=0;d<=5;d++) {
        // Each orbit has neighbours in the other context. Hall on two
        // equally sized fibres requires a matching in the quotient.
        array<int,2> row={a+b,c+d},col={a+c,b+d};
        if(*min_element(row.begin(),row.end())<1 ||
           *min_element(col.begin(),col.end())<1 ||
           *max_element(row.begin(),row.end())>6 ||
           *max_element(col.begin(),col.end())>6 ||
           !((a && d)||(b && c))) continue;
        int reg=(row[0]==row[1] && row[0]==col[0] && row[0]==col[1])?row[0]:0;
        blocks.push_back({{a,b,c,d},row,col,reg});
    }
    vector<array<int,6>> orders;
    array<int,3> p={0,1,2};
    do { for(int mask=0;mask<8;mask++) {
        array<int,6> o;
        for(int k=0;k<3;k++) for(int i=0;i<2;i++) o[2*k+i]=2*p[k]+(i^((mask>>k)&1));
        orders.push_back(o);
    }} while(next_permutation(p.begin(),p.end()));
    vector<pair<int,int>> pairs;
    for(int a=0;a<6;a++) for(int b=a+1;b<6;b++) if(a/2!=b/2) pairs.emplace_back(a,b);
    auto regok=[](int a,int b){return !a || !b || (a==3 && (b==3 || b==4)) || (a==4 && b==3);};
    long long degree=0,regular=0,sumset=0,triangle=0,canonical=0;
    for(const auto& ab:blocks) for(const auto& ac:blocks) {
        if(!context(ab.row[0],ac.row[0],ab.row[1],ac.row[1])) continue;
        for(const auto& bc:blocks) {
            if(!context(ab.col[0],bc.row[0],ab.col[1],bc.row[1]) ||
               !context(ac.col[0],bc.col[0],ac.col[1],bc.col[1])) continue;
            degree++;
            if(!regok(ab.regular,ac.regular) || !regok(ab.regular,bc.regular) ||
               !regok(ac.regular,bc.regular)) continue;
            regular++;
            bool valid=true,has_triangle=false;
            for(int a=0;a<2;a++) for(int b=0;b<2;b++) for(int c=0;c<2;c++) {
                int x=ab.x[2*a+b],y=ac.x[2*a+c],z=bc.x[2*b+c];
                if(x && y && z) {has_triangle=true; if(x+y+z>6) valid=false;}
            }
            if(!valid) continue;
            sumset++;
            // Merging each fibre would otherwise give a six-event GHZ graph.
            if(!has_triangle) continue;
            triangle++;
            int q[6][6]={};
            for(int i=0;i<2;i++) for(int j=0;j<2;j++) {
                q[i][2+j]=q[2+j][i]=ab.x[2*i+j];
                q[i][4+j]=q[4+j][i]=ac.x[2*i+j];
                q[2+i][4+j]=q[4+j][2+i]=bc.x[2*i+j];
            }
            Row key;
            for(int i=0;i<12;i++) key[i]=q[pairs[i].first][pairs[i].second];
            bool least=true;
            for(auto o:orders) {
                Row other;
                for(int i=0;i<12;i++) other[i]=q[o[pairs[i].first]][o[pairs[i].second]];
                if(other<key) {least=false;break;}
            }
            if(!least) continue;
            canonical++;
            for(int i=0;i<12;i++) cout << key[i];
            cout << '\n';
        }
    }
    cerr << "{\"pair_blocks\":"<<blocks.size()<<",\"after_degree\":"<<degree
         <<",\"after_regular\":"<<regular<<",\"after_sumset\":"<<sumset
         <<",\"after_quotient_triangle\":"<<triangle<<",\"classes\":"<<canonical<<"}\n";
}
