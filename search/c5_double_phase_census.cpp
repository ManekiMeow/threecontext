// Exhaust ALL triangle-free translation-normalized shifts for input quotients.
// Same gauge as event30_c5_general_phases.py, independently implemented.
// c++ -O3 -std=c++17 search/c5_double_phase_census.cpp -o /tmp/c5-phases
// /tmp/c5-phases < /tmp/c5-unresolved.txt > /tmp/c5-phases.jsonl
#include <algorithm>
#include <array>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
array<pair<int,int>,12> pairs;
array<array<int,3>,8> triangles;
array<vector<int>,12> domains,incident;
array<int,12> assigned;
int sums[32][32],rep[32],index_of[6][6];
unsigned long long leaves,prefixes;
bool valid(int t) {
    auto x=triangles[t];
    return assigned[x[0]]<0 || assigned[x[1]]<0 || assigned[x[2]]<0 ||
           !(sums[assigned[x[0]]][assigned[x[1]]] & assigned[x[2]]);
}
void visit() {
    prefixes++;
    int choice=-1;
    vector<int> best;
    for(int i=0;i<12;i++) if(assigned[i]<0) {
        vector<int> values;
        for(int mask:domains[i]) {
            assigned[i]=mask;
            bool ok=true;
            for(int t:incident[i]) if(!valid(t)) {ok=false;break;}
            if(ok) values.push_back(mask);
        }
        assigned[i]=-1;
        if(values.empty()) return;
        if(choice<0 || values.size()<best.size()) {choice=i;best=values;}
    }
    if(choice<0) {leaves++;return;}
    for(int mask:best) {assigned[choice]=mask;visit();}
    assigned[choice]=-1;
}
int main() {
    int ix=0;
    for(int a=0;a<6;a++) for(int b=a+1;b<6;b++) if(a/2!=b/2) {
        pairs[ix]={a,b};index_of[a][b]=ix++;
    }
    ix=0;
    for(int a=0;a<2;a++) for(int b=2;b<4;b++) for(int c=4;c<6;c++) {
        triangles[ix]={index_of[a][b],index_of[b][c],index_of[a][c]};
        for(int i:triangles[ix]) incident[i].push_back(ix);
        ix++;
    }
    for(int a=0;a<32;a++) {
        rep[a]=a;
        for(int shift=0;shift<5;shift++) {
            int mask=0;
            for(int i=0;i<5;i++) if(a>>i&1) mask|=1<<((i+shift)%5);
            rep[a]=min(rep[a],mask);
        }
        for(int b=0;b<32;b++) for(int i=0;i<5;i++) for(int j=0;j<5;j++)
            if((a>>i&1) && (b>>j&1)) sums[a][b]|=1<<((i+j)%5);
    }
    string key;
    while(cin>>key) {
        if(key.size()!=12 || key.find_first_not_of("012345")!=string::npos) return 2;
        array<int,6> component={0,1,2,3,4,5};
        array<bool,12> fixed={};
        vector<int> order;
        for(int i=0;i<12;i++) if(key[i]=='1') order.push_back(i);
        for(int i=0;i<12;i++) if(key[i]!='1') order.push_back(i);
        int tree=0;
        for(int i:order) {
            auto [a,b]=pairs[i];
            if(key[i]!='0' && key[i]!='5' && component[a]!=component[b]) {
                fixed[i]=true;tree++;
                int old=component[b],now=component[a];
                for(int j=0;j<6;j++) if(component[j]==old) component[j]=now;
            }
        }
        if(tree!=5) {cerr<<"No proper-subset tree: "<<key<<'\n';return 3;}
        unsigned long long raw=1,gauged=1;
        for(int i=0;i<12;i++) {
            domains[i].clear();int all=0;
            for(int mask=0;mask<32;mask++) if(__builtin_popcount((unsigned)mask)==key[i]-'0') {
                all++;if(!fixed[i] || rep[mask]==mask) domains[i].push_back(mask);
            }
            raw*=all;gauged*=domains[i].size();
            assigned[i]=domains[i].size()==1?domains[i][0]:-1;
        }
        if(raw!=3125*gauged) return 4;
        leaves=prefixes=0;bool ok=true;
        for(int t=0;t<8;t++) if(!valid(t)) ok=false;
        if(ok) visit();
        cout<<"{\"key\":\""<<key<<"\",\"gauge_assignments\":"<<gauged
            <<",\"triangle_free_assignments\":"<<leaves<<",\"prefixes\":"<<prefixes<<"}"<<endl;
    }
}
