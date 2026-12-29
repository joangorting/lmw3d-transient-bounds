// Smith A4.5. Independent full geometry enumeration and streaming interval test.
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>
#include <limits>
#pragma STDC FENV_ACCESS ON
using namespace std;
using Z=long long;
constexpr Z T=2394000000LL;
using V=vector<double>;
void need(bool good,const char *reason){
    if(!good){fprintf(stderr,"REJECT %s\n",reason);exit(1);}
}
template<class A> A get(FILE* f){
    A x;
    need(fread(&x,sizeof x,1,f)==1,"SHORT");
    return x;
}
V vectorIn(FILE* f,int n){
    V a(n);
    need(fread(a.data(),8,n,f)==size_t(n),"TRUNCATED");
    for(double x:a)need(isfinite(x)&&x>=0&&x<100,"VALUE");
    return a;
}
void eof(FILE*f){need(getc(f)==EOF&&feof(f)&&!ferror(f),"EXTRA");}
// Signed upper endpoints of x and -x. Rounding toward +infinity.
struct Box{
    double p,m;
    Box(double a=0):p(a),m(-a){}
    Box(double p_,double m_):p(p_),m(m_){}
    double absmax()const{return max(p,m);}
};
Box operator+(Box a,Box b){return {a.p+b.p,a.m+b.m};}
Box operator-(Box a,Box b){return {a.p+b.m,a.m+b.p};}
Box operator*(Box a,Box b){
    if(a.m<=0&&b.m<=0)return {a.p*b.p,a.m*(-b.m)};
    return {max({a.p*b.p,a.m*b.m,(-a.p)*b.m,(-a.m)*b.p}),
            max({a.p*b.m,a.m*b.p,(-a.p)*b.p,(-a.m)*b.m})};
}
Box inv(Box x){need(x.m<0,"DIV");return {1./(-x.m),-1./x.p};}
Box rat(Z a,Z b=1){
    need(a>=0&&a<(1LL<<53)&&b>0&&b<(1LL<<53),"RATIO");
    return {double(a)/double(b),-double(a)/double(b)};
}
struct Speed{Z p,d;};
struct Node{
    int z,x,y,mat,bank,count=0;
    Box diag[2],edge[2][6],sc,ff,ft;
    int near[6];
};
using Key=tuple<int,int,int>;
Key fold(int z,int x,int y){return {z,max(abs(x),abs(y)),min(abs(x),abs(y))};}
struct Core{
    int r,l,H,n,anchor;
    Speed u,v;
    vector<Node> nodes;
    set<Z> cuts;
    Box beta[6],decay[6],q;
    Core(int R,int L,int h,int mode):r(R),l(L),H(h){
        u=Speed{3,1};v=u;
        if(mode==1)u={800,267};
        if(mode==2){u={57,20};v={63,20};}
        if(mode==3){u={63,20};v={57,20};}
        for(Z t:{0,5,10,20,30,40,50,60})cuts.insert(t*T);
        for(int bank:{1,2}){
            Speed s=bank==1?u:v;
            for(Z j=0;j<=(bank==1?80:120);j+=H){
                need(j*s.d*T%s.p==0,"KNOT");
                cuts.insert((bank==1?0:15*T/2)+j*s.d*T/s.p);
            }
        }
        int bs[]={2470,13845,12220,26455,8320,1690},ds[]={127,317,1150,3110,14000,38700};
        for(int i=0;i<6;i++){beta[i]=rat(bs[i],10000000);decay[i]=rat(ds[i],10000);}
        map<Key,int> ids;
        for(int z=0;z<l;z++)
          for(int x=1-11*r;x<11*r;x+=2)for(int y=1-11*r;y<11*r;y+=2){
            if(min(abs(x),abs(y))>=9*r)continue;
            ids[fold(z,x,y)]++;
          }
        for(auto& [key,id]:ids){
            auto [z,x,y]=key;
            int a=(x+r)/(2*r),b=(y+r)/(2*r);
            int column=(a==3&&b==0)?1:(a==b&&(b==2||b==0)?2:0);
            // Zero-based Smith rows. The upper rod segments never move.
            int m=3,bank=0;
            if(z>=9*l/10){
                if(column)m=1;
            }else if(z>=l/10&&a<5&&a+b<=7){
                m=(a>3||a+b>5)?2:0;
                bank=column;
            }
            Node c{};
            c.z=z*200/l;c.x=x;c.y=y;c.mat=m;c.bank=bank;c.count=id;
            id=int(nodes.size());
            nodes.push_back(c);
        }
        n=int(nodes.size());
        anchor=n/2-n/l;
        const int D[][2]={{1423913,356306},{1423913,356306},{1425611,350574},{1634227,264002}};
        const int A[][2]={{10402060,87662170},{10952060,91462170},{10992630,99256340},{2660573,49363510}};
        const int S[]={17555500,17555500,17177680,27596930};
        const int F[]={6477691,6477690,7503284,0},G[]={1127328,1127328,1378004,0};
        for(auto& c:nodes){
            int m=c.mat;
            c.sc=rat(S[m],1000000000);c.ff=rat(F[m],1000000000);c.ft=rat(G[m],10000000);
            for(int g:{0,1}){
                c.diag[g]=rat(A[m][g]+(g?0:S[m]),1000000000);
                for(int k=0;k<6;k++){
                    int ax=k/2,s=2*(k%2)-1;
                    auto it=ids.find(fold(c.z*l/200+(ax==2?s:0),c.x+(ax==0?2*s:0),c.y+(ax==1?2*s:0)));
                    int j=c.near[k]=it==ids.end()?-1:it->second;
                    Z h0=ax==2?200/l:20/r;
                    Box a=rat(D[m][g],1000000),coef=2*a;
                    if(j>=0){
                        Box b=rat(D[nodes[j].mat][g],1000000);
                        coef=coef*b*inv(a+b);
                    }
                    c.edge[g][k]=coef*rat(1,h0*h0);
                    c.diag[g]=c.diag[g]+c.edge[g][k];
                }
            }
        }
    }
    Box overlap(int i,Z t)const{
        auto& c=nodes[i];
        if(!c.bank)return 0;
        bool first=c.bank==1;
        Speed s=first?u:v;
        Z den=T*s.d;
        Z motion=min((first?80:120)*den,s.p*max(0LL,t-(first?0:15*T/2)));
        Z tip=first?100*den+motion:180*den-motion;
        return rat(clamp((c.z/H+1)*H*den-tip,0LL,H*den),H*den);
    }
    Box birth(int i,Box f,const V& y)const{
        const auto& c=nodes[i];
        return (c.ff-f*rat(1,1000000000))*y[i]+c.ft*y[i+n];
    }
    Box spatial(int i,int g,Box f,const V& y)const{
        const auto& c=nodes[i];
        Box a=g?c.sc*y[i]:Box(0);
        for(int k=0;k<6;k++)if(c.near[k]>=0)a=a+c.edge[g][k]*y[c.near[k]+g*n];
        return a-(c.diag[g]+rat(g?380:55,100000)*f)*y[i+g*n];
    }
    void startup(FILE *f,const V& y){
        double lo=get<double>(f),hi=get<double>(f);
        need(.98<lo&&lo<hi&&hi<1.01,"Q");
        q=Box(hi,-lo);
        auto x=vectorIn(f,2*n);
        need(equal(x.begin(),x.end(),y.begin()),"INITIAL");
        for(int side:{0,1})for(int up:{0,1}){
            auto w=vectorIn(f,2*n);
            need(w[anchor]==1,"ANCHOR");
            for(int i=0;i<n;i++){
                Box frac=overlap(i,0),P=birth(i,frac,w)*(side?hi:lo);
                for(int g=0;g<8;g++){
                    int j=i+g*n;
                    if(g<2){
                        need(w[j]>1e-14,"STATIC_POS");
                        Box res=spatial(i,g,frac,w)+(g?Box(0):P);
                        bool negative=j==anchor?!side:bool(up);
                        need((negative?res.p:res.m)<0,"STATIC_SIGN");
                    }
                    if(side==up){
                        Box exact=g<2?Box(w[j]):P;
                        Box gap=up?exact-y[j]:Box(y[j])-exact;
                        need(gap.p<=-(rat(2,100000000)*y[j]).m,"INIT_GAP");
                    }
                }
            }
        }
        eof(f);
    }
    Box power(const V& y,Z t) const{
        Box total;
        for(int i=0;i<n;i++)total=total+birth(i,overlap(i,t),y)*nodes[i].count;
        return total;
    }
    void piece(const array<V,7>& Y,Z a,Z b,Box inverse,double& sum)const{
        Box dt=rat(b-a,T);
        double worst=0;
        Box left[7],right[7],weights[8];
        for(int k=0;k<=7;k++)weights[k]=rat(k,7);
        for(int i=0;i<n;i++){
            Box f[]={overlap(i,a),overlap(i,b)},src[2][7];
            for(int side:{0,1})for(int k=0;k<7;k++)src[side][k]=q*birth(i,f[side],Y[k]);
            for(int g=0;g<8;g++){
                int j=i+g*n;
                if(g>=2&&nodes[i].mat==3){
                    for(auto& x:Y)need(x[j]==0,"INERT");
                    continue;
                }
                double low=100;
                for(int k=0;k<7;k++){
                    const V& y=Y[k];
                    low=min(low,y[j]);
                    Box derivative;
                    if(k>0)derivative=Box(k)*(Box(y[j])-Y[k-1][j]);
                    if(k<6)derivative=derivative+Box(6-k)*(Box(Y[k+1][j])-y[j]);
                    Box delay;
                    if(!g)for(int t=0;t<6;t++)delay=delay+beta[t]*y[(2+t)*n+i];
                    for(int side:{0,1}){
                        Box rhs;
                        if(g<2){
                            rhs=spatial(i,g,f[side],y);
                            if(!g)rhs=rhs+rat(9935,10000)*src[side][k]+delay;
                            rhs=rhs*(g?250000:12500000);
                        }else rhs=decay[g-2]*(src[side][k]-y[j]);
                        (side?right:left)[k]=rhs*dt-derivative;
                    }
                }
                need(low>1e-16,"CONTROL");
                double w=max(left[0].absmax(),right[6].absmax());
                for(int k=1;k<=6;k++)w=max(w,(weights[7-k]*left[k]+weights[k]*right[k-1]).absmax());
                worst=max(worst,w/low);
            }
        }
        sum+=worst;
        need(sum<.001,"DEFECT");
        printf("%lld %lld %lld",a,b,Z(ceil(worst*1e12)));
        for(int k=0;k<8;k++){
            Box p;
            if(k<7)p=weights[7-k]*power(Y[k],a);
            if(k)p=p+weights[k]*power(Y[k-1],b);
            p=p*inverse*1e10;
            need(p.m<0&&p.p<1e12,"POWER");
            printf(" %lld %lld",Z(floor(-p.m)),Z(ceil(p.p)));
        }
        puts("");
    }
};
int main(int argc,char**argv){
    need(argc==3,"ARGS");
    need(numeric_limits<double>::is_iec559&&sizeof(double)==8&&fesetround(FE_UPWARD)==0,"IEEE");
    volatile double a=1,tiny=0x1p-54;
    need(a+tiny>1&&a-tiny==1,"ROUND");
    int R=get<int>(stdin),L=get<int>(stdin),H=get<int>(stdin),mode=get<int>(stdin);
    need((R==1||R==2||R==4)&&(L==10||L==40)&&(H==20||(H==5&&L==40))&&mode>=0&&mode<4,"HEADER");
    string id=to_string(R)+"-"+to_string(L)+"-"+to_string(H)+"-"+array<string,4>{"nom","bar","low","high"}[mode];
    need(id==argv[1],"CASE");
    Core m(R,L,H,mode);
    array<V,7> y;
    y[0]=vectorIn(stdin,8*m.n);
    FILE* init=fopen(argv[2],"rb");
    need(init,"FILE");
    m.startup(init,y[0]);
    fclose(init);
    Box invP=inv(m.power(y[0],0));
    double sum=0;
    Z t=0;
    while(t<60*T){
        Z b=get<Z>(stdin);
        need(t<b&&b<=*m.cuts.upper_bound(t),"TIME");
        for(int k=1;k<=6;k++)y[k]=vectorIn(stdin,8*m.n);
        m.piece(y,t,b,invP,sum);
        t=b;
        y[0].swap(y[6]);
    }
    eof(stdin);
    need(fegetround()==FE_UPWARD&&!fetestexcept(FE_INVALID|FE_DIVBYZERO|FE_OVERFLOW|FE_UNDERFLOW),"FP");
    need(fflush(stdout)==0&&!ferror(stdout),"WRITE");
    fprintf(stderr,"PASS %s defect %.10g\n",argv[1],sum);
}
