// Deterministic fixed-point enclosure of one Chebyshev patch.
// Build with -ftrapv and assertions enabled. No floating-point operations.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>

#ifdef NDEBUG
#error "The enclosure requires assertions"
#endif

using std::max;
using std::min;
using I = std::int64_t;
using W = __int128_t;
constexpr int N=15, M=1536;
constexpr I S=I(1)<<42, Q=I(1)<<24;
constexpr I EVAL=N*N+N;
constexpr I LIMIT=I(1)<<55;
using Row=std::array<I,N>;
using Poly=std::array<Row,N>;
using Angle=std::array<I,4>;

I absolute(I x) { return x<0 ? -x : x; }
I ceil_shift(I x, int k) {
    assert(x>=0 && k>=0 && k<=45);
    return (x+((I(1)<<k)-1))>>k;
}
I scale(I t, I x) { return I((W(t)*x)/S); }

// At each step the discarded remainder is less than one in units of 1/S.
// Its contribution to the final value is multiplied by a T polynomial.
I clenshaw(const Row& c, I x) {
    I a=0,b=0;
    for (int k=N-1; k>0; --k) {
        const I next=scale(a,2*x)-b+c[k];
        b=a;
        a=next;
    }
    return scale(a,x)-b+c[0];
}
I eval(const Poly& P, I z, I v) {
    Row partial;
    for(int i=0; i<N; ++i) partial[i]=clenshaw(P[i],v);
    return clenshaw(partial,z);
}

I cdf_floor(I t, I A, I B) {
    // CDF times Q for the sum of two independent uniforms on [0,A], [0,B].
    // The second interval must be non-degenerate. Returns the exact floor.
    assert(0<=A && A<=B && B>0 && B<8*S);
    if(t<=0) return 0;
    if(t>=A+B) return Q;
    W numer,denom;
    if(t<A) {
        numer=W(t)*t;
        denom=2*W(A)*B;
    } else if(t<=B) {
        numer=2*t-A;
        denom=2*B;
    } else {
        I r=A+B-t;
        denom=2*W(A)*B;
        numer=denom-W(r)*r;
    }
    assert(0<=numer && numer<=denom);
    return I(numer*Q/denom);
}

I fraction(I d, I radius, I a, I b, bool upper) {
    // Enclose the fraction with |center + linear part| <= radius.
    if(radius<0) return 0;
    if(a>b) std::swap(a,b);
    if(b==0) return d<=radius ? Q : 0;
    const I middle=a+b-d;
    const I f=cdf_floor(middle+radius,2*a,2*b)-cdf_floor(middle-radius,2*a,2*b);
    return std::clamp<I>(upper ? f+1 : f-1,0,Q);
}

struct Patch {
    Poly P[3]={}, grad[2]={};
    I err[3]={}, slope[3][2]={}, H[3]={};
    Angle table[M+1];
    I pi_lo,pi_hi;
    int max_depth;
    W lower=0,upper=0;
    I leaves=0,partial=0,wide=0,visits=0;

    void read() {
        std::cin >> max_depth >> pi_lo >> pi_hi;
        assert(max_depth>=0 && max_depth<=22 && pi_lo>=3*S && pi_hi<4*S);
        assert(pi_hi-pi_lo==1);
        for(I& e:err) {
            std::cin >> e;
            assert(e>=0 && e<S);
        }
        for(int m=0;m<3;m++) {
            I norm=0;
            for(I i=0;i<N;i++) for(I j=0;j<N;j++) {
                I c;
                std::cin >> c;
                I u=absolute(c);
                P[m][i][j]=c;
                norm+=u;
                assert(norm<LIMIT);
                slope[m][0]+=u*i*i;
                slope[m][1]+=u*j*j;
                if(m==1) {
                    H[0]+=u*(i*i*(i*i-1)/3);
                    H[1]+=u*(i*i*j*j);
                    H[2]+=u*(j*j*(j*j-1)/3);
                    for(I k=i-1;k>=0;k-=2) grad[0][k][j]+=c*i*(k==0?1:2);
                    for(I k=j-1;k>=0;k-=2) grad[1][i][k]+=c*j*(k==0?1:2);
                }
            }
            assert(slope[m][0]<LIMIT && slope[m][1]<LIMIT);
        }
        for(I h:H) assert(h>=0 && h<LIMIT);
        for(auto& row:table) {
            for(I& a:row) { std::cin>>a; assert(absolute(a)<4*S); }
            assert(row[0]<=row[1] && row[2]>=0 && (row[3]<0 || row[3]>=row[2]));
        }
        assert(std::cin.good());
    }

    I radius(int m, int i, int j) const {
        return err[m]+EVAL+ceil_shift(slope[m][0],i)+ceil_shift(slope[m][1],j);
    }

    void visit(I z,I v,int i,int j) {
        ++visits;
        ++leaves;
        const int depth=i+j;
        const I t=eval(P[0],z,v), dt=radius(0,i,j);
        I lo=t-dt, hi=t+dt;
        if(hi<S/4 || lo>3*S/4) return;
        const bool complete=lo>=S/4 && hi<=3*S/4;
        lo=max(lo,S/4);
        hi=min(hi,3*S/4);
        const I left=(lo-S/4)*(2*M)/S;
        const I right=((hi-S/4)*(2*M)+S-1)/S;
        assert(left>=0 && left<=right && right<=M);
        const auto& L=table[left];
        const auto& R=table[right];
        const I bmin=min(L[2],R[2]);
        // When a cell straddles t=1/2 use the equatorial entry.
        const I bmax=left<=M/2 && M/2<=right ? table[M/2][3] : max(L[3],R[3]);
        if(bmax<0) return;
        assert(L[0]<=R[1] && bmin<=bmax);
        const I center=(L[0]+R[1])/2;
        const I ang=max(center-L[0],R[1]-center);
        const I phi=absolute(eval(P[1],z,v)+center);
        const I period=2*pi_lo;
        const I rem=phi%period;
        const I dist=min(rem,period-rem);
        const I reduction=(phi/period+1)*2*(pi_hi-pi_lo);
        const I delta=radius(1,i,j)+ang+reduction;
        if(dist-delta>bmax) return;
        I low=Q, high=Q;
        if(!complete || dist+delta>=bmin) {
            if(depth<max_depth) {
                --leaves;
                const bool vertical=(W(slope[1][1]+5*slope[0][1])<<i)>
                                    (W(slope[1][0]+5*slope[0][0])<<j);
                I a=vertical ? 0 : S>>(i+1);
                I b=vertical ? S>>(j+1) : 0;
                visit(z-a,v-b,i+(!vertical),j+vertical);
                visit(z+a,v+b,i+(!vertical),j+vertical);
                return;
            }
            ++partial;
            const I a=absolute(eval(grad[0],z,v))>>i;
            const I b=absolute(eval(grad[1],z,v))>>j;
            const I taylor=ceil_shift(H[0],2*i+1)+ceil_shift(H[1],i+j)
                           +ceil_shift(H[2],2*j+1);
            const I error=err[1]+EVAL+ang+reduction+taylor
                         +ceil_shift(EVAL,i)+ceil_shift(EVAL,j)+2;
            low=0;
            if(a+b+error+bmax<pi_lo) {
                if(complete && bmin>error)
                    low=fraction(dist,bmin-error,a,b,false);
                high=fraction(dist,bmax+error,a,b,true);
            } else ++wide;
        }
        assert(0<=low && low<=high && high<=Q);
        const I rho=eval(P[2],z,v), dr=radius(2,i,j);
        assert(rho+dr>=0 && rho+dr<512*S);
        const W size=W(1)<<(max_depth-depth);
        lower+=size*max<I>(0,rho-dr)*low;
        upper+=size*(rho+dr)*high;
    }
};

std::string decimal(W v) {
    assert(v>=0);
    if(v<10) return std::to_string(int(v));
    return decimal(v/10)+char('0'+int(v%10));
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int count;
    std::cin >> count;
    assert(count>0);
    for(int j=0;j<count;j++) {
        Patch p;
        p.read();
        p.visit(0,0,0,0);
        assert(p.visits==2*p.leaves-1 && p.lower<=p.upper);
        std::cout<<decimal(p.lower)<<" "<<decimal(p.upper)<<" "<<p.leaves
                 <<" "<<p.partial<<" "<<p.wide<<"\n";
    }
}
