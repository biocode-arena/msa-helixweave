#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using std::array;
using std::size_t;
using std::string;
using std::vector;

struct Record { string name, seq; };
static vector<Record> g_seq;
static vector<vector<float>> g_dist;
static bool g_long_gaps=false;
static bool g_internal_inserts=false;

static vector<Record> read_fasta(const string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open input: " + path);
    vector<Record> records;
    string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (!line.empty() && line[0] == '>') records.push_back({line.substr(1), {}});
        else {
            if (records.empty()) throw std::runtime_error("sequence before FASTA header");
            for (unsigned char c : line) if (!std::isspace(c)) {
                if (c == '-' || c == '.') continue;
                records.back().seq.push_back((char)std::toupper(c));
            }
        }
    }
    if (records.empty()) throw std::runtime_error("empty FASTA input");
    for (const auto& r : records)
        if (r.seq.empty()) throw std::runtime_error("empty sequence: " + r.name);
    return records;
}

static constexpr const char* AA = "ARNDCQEGHILKMFPSTWYV";
static constexpr int B62[20][20] = {
 { 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0},
 {-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3},
 {-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3},
 {-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3},
 { 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
 {-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2},
 {-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2},
 { 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3},
 {-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3},
 {-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3},
 {-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1},
 {-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2},
 {-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1},
 {-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1},
 {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2},
 { 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2},
 { 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0},
 {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3},
 {-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1},
 { 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4}
};

static array<int,256> make_aa_index() {
    array<int,256> x{}; x.fill(-1);
    for (int i=0;i<20;++i) { x[(unsigned char)AA[i]]=i; x[(unsigned char)std::tolower(AA[i])]=i; }
    return x;
}
static const auto AAIDX = make_aa_index();
static inline int sub_score(char a, char b) {
    int x=AAIDX[(unsigned char)a], y=AAIDX[(unsigned char)b];
    if (x>=0 && y>=0) return B62[x][y];
    if (a==b && a!='X') return 2;
    return -1;
}

struct PostEntry { int pos; float probability; };
struct PairMap {
    vector<int> to;
    vector<vector<PostEntry>> posterior;
    float identity=0, positive=0, coverage=0;
};

// Affine overlap alignment; unmatched terminal extensions are free.
static std::pair<PairMap,PairMap> align_pair(const string& a, const string& b) {
    const int na=(int)a.size(), nb=(int)b.size();
    const int NEG=std::numeric_limits<int>::min()/8, GO=-85, GE=g_long_gaps?-2:-9;
    vector<int> pm(nb+1,NEG), px(nb+1,NEG), py(nb+1,NEG);
    vector<int> cm(nb+1,NEG), cx(nb+1,NEG), cy(nb+1,NEG);
    vector<uint8_t> trace((size_t)(na+1)*(nb+1),0);
    pm[0]=0;
    for (int j=1;j<=nb;++j) { py[j]=0; trace[j]=(uint8_t)((j==1?0:2)<<4); }
    int endi=na, endj=nb, best=NEG;
    for (int i=1;i<=na;++i) {
        cm[0]=NEG; cy[0]=NEG; cx[0]=0;
        trace[(size_t)i*(nb+1)]=(uint8_t)((i==1?0:1)<<2);
        for (int j=1;j<=nb;++j) {
            int pred=0, v=pm[j-1];
            if (px[j-1]>v) {v=px[j-1];pred=1;}
            if (py[j-1]>v) {v=py[j-1];pred=2;}
            cm[j]=v+10*sub_score(a[i-1],b[j-1]);
            int xp=0; v=pm[j]+GO;
            if (px[j]+GE>v) {v=px[j]+GE;xp=1;}
            cx[j]=v;
            int yp=0; v=cm[j-1]+GO;
            if (cy[j-1]+GE>v) {v=cy[j-1]+GE;yp=2;}
            cy[j]=v;
            trace[(size_t)i*(nb+1)+j]=(uint8_t)(pred|(xp<<2)|(yp<<4));
        }
        if (cm[nb]>best) {best=cm[nb];endi=i;endj=nb;}
        if (i==na) for (int j=1;j<=nb;++j) if (cm[j]>best) {
            best=cm[j];endi=na;endj=j;
        }
        pm.swap(cm); px.swap(cx); py.swap(cy);
    }
    PairMap ab,ba; ab.to.assign(na,-1); ba.to.assign(nb,-1);
    int i=endi,j=endj,state=0, aligned=0, ident=0, positive=0;
    while (i>0 && j>0) {
        uint8_t tr=trace[(size_t)i*(nb+1)+j];
        if (state==0) {
            ab.to[i-1]=j-1; ba.to[j-1]=i-1; ++aligned;
            int sc=sub_score(a[i-1],b[j-1]);
            ident += (a[i-1]==b[j-1]); positive += (sc>0);
            state=tr&3; --i;--j;
        } else if (state==1) { state=(tr>>2)&3; --i; }
        else { state=(tr>>4)&3; --j; }
    }
    float den=(float)std::max(1,aligned);
    ab.identity=ba.identity=ident/den;
    ab.positive=ba.positive=positive/den;
    ab.coverage=ba.coverage=aligned/(float)std::max(1,std::min(na,nb));
    return {std::move(ab),std::move(ba)};
}

static bool detect_internal_inserts(size_t medianLength) {
    if(!g_long_gaps)return false;
    int anchor=0;
    for(int i=1;i<(int)g_seq.size();++i)
        if(std::llabs((long long)g_seq[i].seq.size()-(long long)medianLength)<
           std::llabs((long long)g_seq[anchor].seq.size()-(long long)medianLength))anchor=i;
    int threshold=std::max<int>(120,(int)(0.35*medianLength));
    for(int i=0;i<(int)g_seq.size();++i)if(i!=anchor&&g_seq[i].seq.size()>medianLength+threshold){
        if((long double)g_seq[i].seq.size()*g_seq[anchor].seq.size()>50000000.0L)return true;
        auto mapping=align_pair(g_seq[i].seq,g_seq[anchor].seq).first.to;
        int first=0;while(first<(int)mapping.size()&&mapping[first]<0)++first;
        int last=(int)mapping.size()-1;while(last>=first&&mapping[last]<0)--last;
        int run=0,best=0;for(int p=first;p<=last;++p){if(mapping[p]<0)best=std::max(best,++run);else run=0;}
        if(best>=threshold)return true;
    }
    return false;
}

static inline float logadd(float a,float b) {
    if (a<b) std::swap(a,b);
    if (b < -1.0e20f) return a;
    return a+std::log1p(std::exp(b-a));
}
static inline float logadd3(float a,float b,float c) { return logadd(logadd(a,b),c); }

// A compact pair-HMM/CRF posterior over the overlap selected above. These
// probabilities soften the single optimal pair alignment and supply useful
// alternatives in ambiguous remote-homology regions.
static void compute_posterior(const string& fulla,const string& fullb,PairMap& ab,PairMap& ba) {
    int sa=0; while(sa<(int)ab.to.size() && ab.to[sa]<0) ++sa;
    int ea=(int)ab.to.size()-1; while(ea>=sa && ab.to[ea]<0) --ea;
    ab.posterior.assign(fulla.size(),{}); ba.posterior.assign(fullb.size(),{});
    if (ea<sa) return;
    int sb=ab.to[sa], eb=ab.to[ea];
    if (sb>eb) std::swap(sb,eb);
    // Retain a little context around the overlap endpoints.
    sa=std::max(0,sa-6); ea=std::min((int)fulla.size()-1,ea+6);
    sb=std::max(0,sb-6); eb=std::min((int)fullb.size()-1,eb+6);
    int na=ea-sa+1,nb=eb-sb+1,stride=nb+1;
    const float NEG=-1.0e30f,GO=3.7f,GE=g_long_gaps?0.08f:0.47f;
    size_t cells=(size_t)(na+1)*(nb+1);
    vector<float> fm(cells,NEG),fx(cells,NEG),fy(cells,NEG);
    fm[0]=0;
    for(int i=1;i<=na;++i)fx[(size_t)i*stride]=-GO-(i-1)*GE;
    for(int j=1;j<=nb;++j)fy[j]=-GO-(j-1)*GE;
    for(int i=1;i<=na;++i)for(int j=1;j<=nb;++j){
        size_t z=(size_t)i*stride+j,diag=z-stride-1,up=z-stride;
        float emit=0.56f*sub_score(fulla[sa+i-1],fullb[sb+j-1]);
        fm[z]=emit+logadd3(fm[diag],fx[diag],fy[diag]);
        fx[z]=logadd(fm[up]-GO,fx[up]-GE);
        fy[z]=logadd(fm[z-1]-GO,fy[z-1]-GE);
    }
    float part=logadd3(fm[cells-1],fx[cells-1],fy[cells-1]);
    vector<float> bmnext(nb+1,NEG),bxnext(nb+1,NEG),bynext(nb+1,NEG);
    vector<float> bm(nb+1,NEG),bx(nb+1,NEG),by(nb+1,NEG);
    for(int i=na;i>=0;--i){
        std::fill(bm.begin(),bm.end(),NEG);std::fill(bx.begin(),bx.end(),NEG);std::fill(by.begin(),by.end(),NEG);
        for(int j=nb;j>=0;--j){
            if(i==na&&j==nb){bm[j]=bx[j]=by[j]=0;continue;}
            float mm=NEG,mx=NEG,my=NEG;
            if(i<na&&j<nb){
                float emit=0.56f*sub_score(fulla[sa+i],fullb[sb+j]);
                mm=emit+bmnext[j+1];
            }
            if(i<na){mx=-GO+bxnext[j];bx[j]=logadd(mm,-GE+bxnext[j]);}
            else bx[j]=mm;
            if(j<nb){my=-GO+by[j+1];by[j]=logadd(mm,-GE+by[j+1]);}
            else by[j]=mm;
            bm[j]=logadd3(mm,mx,my);
            if(i>0&&j>0){
                float lp=fm[(size_t)i*stride+j]+bm[j]-part;
                float p=lp>-20?std::exp(lp):0;
                if(p>=0.008f){
                    int pa=sa+i-1,pb=sb+j-1;
                    ab.posterior[pa].push_back({pb,p});
                    ba.posterior[pb].push_back({pa,p});
                }
            }
        }
        bmnext.swap(bm);bxnext.swap(bx);bynext.swap(by);
    }
    auto trim=[](vector<vector<PostEntry>>& post){
        for(auto& row:post){
            if(row.size()>8){
                std::nth_element(row.begin(),row.begin()+8,row.end(),[](const auto&a,const auto&b){return a.probability>b.probability;});
                row.resize(8);
            }
            std::sort(row.begin(),row.end(),[](const auto&a,const auto&b){return a.probability>b.probability;});
        }
    };
    trim(ab.posterior);trim(ba.posterior);
}

static int reduced(char c) {
    switch (c) {
        case 'A': case 'G': return 0;
        case 'S': case 'T': return 1;
        case 'D': case 'E': return 2;
        case 'N': case 'Q': return 3;
        case 'K': case 'R': return 4;
        case 'I': case 'L': case 'M': case 'V': return 5;
        case 'F': case 'W': case 'Y': return 6;
        default: return 7;
    }
}
static vector<float> kmer_vector(const string& s) {
    vector<float> v(512,0.0f);
    for (size_t i=0;i+2<s.size();++i) {
        int k=(reduced(s[i])*8+reduced(s[i+1]))*8+reduced(s[i+2]);
        v[k]+=1.0f;
    }
    for (float& x:v) x=std::sqrt(x);
    return v;
}

struct LibEntry { int pos; float weight; };
struct LibPair { vector<vector<LibEntry>> at; };
class ConsistencyLibrary {
public:
    int n=0;
    bool enabled=false;
    vector<PairMap> maps;
    vector<LibPair> lib;
    void build(int threads) {
        n=(int)g_seq.size();
        long double cells=0,maxPairCells=0;
        for (int i=0;i<n;++i) for (int j=i+1;j<n;++j)
        {
            long double pairCells=(long double)g_seq[i].seq.size()*g_seq[j].seq.size();
            cells+=pairCells;maxPairCells=std::max(maxPairCells,pairCells);
        }
        enabled=(n<=46 && cells<=650000000.0L && maxPairCells<=5000000.0L && !g_internal_inserts);
        if (!enabled) return;
        maps.resize((size_t)n*n);
        vector<std::pair<int,int>> jobs;
        for (int i=0;i<n;++i) for (int j=i+1;j<n;++j) jobs.push_back({i,j});
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(threads)
#endif
        for (int q=0;q<(int)jobs.size();++q) {
            int i=jobs[q].first,j=jobs[q].second;
            auto p=align_pair(g_seq[i].seq,g_seq[j].seq);
            compute_posterior(g_seq[i].seq,g_seq[j].seq,p.first,p.second);
            maps[(size_t)i*n+j]=std::move(p.first);
            maps[(size_t)j*n+i]=std::move(p.second);
        }
        for (int i=0;i<n;++i) {
            PairMap self; self.to.resize(g_seq[i].seq.size());
            std::iota(self.to.begin(),self.to.end(),0);
            self.posterior.resize(g_seq[i].seq.size());
            for(int p=0;p<(int)self.posterior.size();++p)self.posterior[p].push_back({p,1});
            self.identity=self.positive=self.coverage=1;
            maps[(size_t)i*n+i]=std::move(self);
        }
        lib.resize((size_t)n*n);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(threads)
#endif
        for (int st=0;st<n*n;++st) {
            int s=st/n,t=st%n;
            if (s==t) continue;
            LibPair result; result.at.resize(g_seq[s].seq.size());
            const auto& direct=maps[(size_t)s*n+t].to;
            for (int i=0;i<(int)direct.size();++i) {
                vector<std::pair<int,float>> votes;
                auto add_vote=[&](int p,float w) {
                    if (p<0) return;
                    for (auto& x:votes) if (x.first==p) {x.second+=w;return;}
                    votes.push_back({p,w});
                };
                add_vote(direct[i],0.5f);
                for(const auto& e:maps[(size_t)s*n+t].posterior[i])
                    add_vote(e.pos,2.0f*e.probability);
                for (int k=0;k<n;++k) if (k!=s && k!=t) {
                    int p=maps[(size_t)s*n+k].to[i];
                    if (p>=0 && p<(int)maps[(size_t)k*n+t].to.size())
                        add_vote(maps[(size_t)k*n+t].to[p],0.25f);
                    const auto& first=maps[(size_t)s*n+k].posterior[i];
                    for(int u=0;u<std::min(4,(int)first.size());++u){
                        int pk=first[u].pos;
                        if(pk<0||pk>=(int)maps[(size_t)k*n+t].posterior.size())continue;
                        const auto& second=maps[(size_t)k*n+t].posterior[pk];
                        for(int v=0;v<std::min(4,(int)second.size());++v)
                            add_vote(second[v].pos,first[u].probability*second[v].probability);
                    }
                }
                std::sort(votes.begin(),votes.end(),[](auto a,auto b){return a.second>b.second;});
                for (int q=0;q<std::min(5,(int)votes.size());++q) if (votes[q].second>=0.08f*n)
                    result.at[i].push_back({votes[q].first,votes[q].second/(float)n});
            }
            lib[st]=std::move(result);
        }
    }
};

struct Profile {
    vector<int> members;
    vector<string> rows;
    size_t width() const { return rows.empty()?0:rows[0].size(); }
};
static vector<vector<int>> profile_pair_maps(const Profile& p) {
    int n=(int)g_seq.size();vector<vector<int>> result((size_t)n*n);
    for(int s=0;s<n;++s)for(int t=0;t<n;++t)if(s!=t)result[(size_t)s*n+t].assign(g_seq[s].seq.size(),-1);
    vector<int> pos(n,0);
    for(size_t c=0;c<p.width();++c){
        vector<std::pair<int,int>> present;
        for(size_t r=0;r<p.rows.size();++r)if(p.rows[r][c]!='-'){
            int s=p.members[r];present.push_back({s,pos[s]++});
        }
        for(const auto& x:present)for(const auto& y:present)if(x.first!=y.first)
            result[(size_t)x.first*n+y.first][x.second]=y.second;
    }
    return result;
}
static void augment_consensus(ConsistencyLibrary& lib,const Profile& a,const Profile& b) {
    if(!lib.enabled)return;
    int n=lib.n;
    auto ma=profile_pair_maps(a),mb=profile_pair_maps(b);
    for(int s=0;s<n;++s)for(int t=0;t<n;++t)if(s!=t){
        auto& lp=lib.lib[(size_t)s*n+t].at;
        for(int i=0;i<(int)ma[(size_t)s*n+t].size();++i){
            int p=ma[(size_t)s*n+t][i];if(p<0||p!=mb[(size_t)s*n+t][i])continue;
            bool found=false;for(auto& e:lp[i])if(e.pos==p){e.weight=std::min(1.7f,e.weight+0.70f);found=true;break;}
            if(!found)lp[i].push_back({p,0.70f});
        }
    }
}
struct ColumnInfo { array<float,20> f{}; float occupied=0; };
static vector<float> profile_weights(const Profile& p) {
    vector<float> w(p.rows.size(),0.0f);
    for(size_t c=0;c<p.width();++c){
        array<int,20> count{};int kinds=0;
        for(const auto& row:p.rows){int a=AAIDX[(unsigned char)row[c]];if(a>=0)++count[a];}
        for(int x:count)kinds+=x>0;
        if(!kinds)continue;
        for(size_t r=0;r<p.rows.size();++r){int a=AAIDX[(unsigned char)p.rows[r][c]];if(a>=0)w[r]+=1.0f/(kinds*count[a]);}
    }
    float sum=std::accumulate(w.begin(),w.end(),0.0f);
    if(sum<=0)std::fill(w.begin(),w.end(),1.0f/std::max<size_t>(1,w.size()));
    else for(float&x:w)x/=sum;
    return w;
}
static vector<ColumnInfo> columns(const Profile& p,const vector<float>& weights) {
    vector<ColumnInfo> c(p.width());
    for (size_t r=0;r<p.rows.size();++r) for (size_t j=0;j<p.rows[r].size();++j) if (p.rows[r][j]!='-') {
        const string& row=p.rows[r];float weight=weights[r];
        int a=AAIDX[(unsigned char)row[j]];
        if (a>=0) c[j].f[a]+=weight;
        else for (int x=0;x<20;++x) c[j].f[x]+=weight/20.0f;
        c[j].occupied+=weight;
    }
    return c;
}
static vector<vector<int>> residue_columns(const Profile& p) {
    vector<vector<int>> result(p.rows.size());
    for (size_t r=0;r<p.rows.size();++r) {
        result[r].assign(g_seq[p.members[r]].seq.size(),-1);
        int pos=0;
        for (int c=0;c<(int)p.rows[r].size();++c) if (p.rows[r][c]!='-') {
            if (pos<(int)result[r].size()) result[r][pos]=c;
            ++pos;
        }
    }
    return result;
}

static Profile align_profiles(const Profile& a, const Profile& b, const ConsistencyLibrary& library) {
    const int na=(int)a.width(), nb=(int)b.width();
    if (!na) return b;
    if (!nb) return a;
    auto wa=profile_weights(a),wb=profile_weights(b);
    auto ca=columns(a,wa), cb=columns(b,wb);
    float crossDistance=0;
    if(!g_dist.empty()){
        for(int x:a.members)for(int y:b.members)crossDistance+=g_dist[x][y];
        crossDistance/=std::max<size_t>(1,a.members.size()*b.members.size());
    }
    float close=std::max(0.0f,std::min(1.0f,(0.60f-crossDistance)/0.22f));
    float openOcc=5.7f+2.3f*close,openFloor=0.15f+1.85f*close;
    float extOcc=0.48f+0.12f*close,extFloor=0.03f+0.07f*close;
    vector<float> score((size_t)na*nb,0.0f);
    for (int i=0;i<na;++i) for (int j=0;j<nb;++j) {
        float s=0;
        for (int x=0;x<20;++x) if (ca[i].f[x])
            for (int y=0;y<20;++y) if (cb[j].f[y])
                s+=ca[i].f[x]*cb[j].f[y]*(B62[x][y]<0?B62[x][y]*(0.55f+0.45f*close):B62[x][y]);
        s-=0.55f*(ca[i].occupied*(1-cb[j].occupied)+cb[j].occupied*(1-ca[i].occupied));
        score[(size_t)i*nb+j]=s;
    }
    if (library.enabled) {
        auto posa=residue_columns(a), posb=residue_columns(b);
        for (size_t ra=0;ra<a.rows.size();++ra) for (size_t rb=0;rb<b.rows.size();++rb) {
            float pairScale=7.0f*wa[ra]*wb[rb];
            int sa=a.members[ra], sb=b.members[rb];
            const auto& lp=library.lib[(size_t)sa*library.n+sb].at;
            for (int pa=0;pa<(int)lp.size();++pa) {
                int i=posa[ra][pa]; if (i<0) continue;
                for (const auto& e:lp[pa]) if (e.pos>=0 && e.pos<(int)posb[rb].size()) {
                    int j=posb[rb][e.pos];
                    if (j>=0) score[(size_t)i*nb+j]+=pairScale*e.weight;
                }
            }
        }
    }
    const float NEG=-1.0e30f;
    vector<float> pm(nb+1,NEG),px(nb+1,NEG),py(nb+1,NEG),plx(nb+1,NEG),ply(nb+1,NEG);
    vector<float> cm(nb+1,NEG),cx(nb+1,NEG),cy(nb+1,NEG),clx(nb+1,NEG),cly(nb+1,NEG);
    vector<uint8_t> trace((size_t)(na+1)*(nb+1),0);
    pm[0]=0;
    for (int j=1;j<=nb;++j) { py[j]=0; trace[j]=(uint8_t)(j==1?0:(1<<4)); }
    float best=NEG; int endi=na,endj=nb;
    for (int i=1;i<=na;++i) {
        cm[0]=NEG;cy[0]=NEG;cx[0]=0;clx[0]=cly[0]=NEG;
        trace[(size_t)i*(nb+1)]=(uint8_t)(i==1?0:(1<<3));
        float gox=-openOcc*ca[i-1].occupied-openFloor;
        float gex=-extOcc*ca[i-1].occupied-extFloor;
        float lgox=g_long_gaps?-15.0f*ca[i-1].occupied-3.0f:NEG;
        float lgex=-0.035f*ca[i-1].occupied-0.005f;
        for (int j=1;j<=nb;++j) {
            int mp=0; float v=pm[j-1];
            if (px[j-1]>v) {v=px[j-1];mp=1;}
            if (py[j-1]>v) {v=py[j-1];mp=2;}
            if (plx[j-1]>v) {v=plx[j-1];mp=3;}
            if (ply[j-1]>v) {v=ply[j-1];mp=4;}
            cm[j]=v+score[(size_t)(i-1)*nb+j-1];
            bool xp=false;v=pm[j]+gox;
            if (px[j]+gex>v) {v=px[j]+gex;xp=true;}
            cx[j]=v;
            bool lxp=false;v=pm[j]+lgox;
            if(plx[j]+lgex>v){v=plx[j]+lgex;lxp=true;}
            clx[j]=v;
            float goy=-openOcc*cb[j-1].occupied-openFloor;
            float gey=-extOcc*cb[j-1].occupied-extFloor;
            float lgoy=g_long_gaps?-15.0f*cb[j-1].occupied-3.0f:NEG;
            float lgey=-0.035f*cb[j-1].occupied-0.005f;
            bool yp=false;v=cm[j-1]+goy;
            if (cy[j-1]+gey>v) {v=cy[j-1]+gey;yp=true;}
            cy[j]=v;
            bool lyp=false;v=cm[j-1]+lgoy;
            if(cly[j-1]+lgey>v){v=cly[j-1]+lgey;lyp=true;}
            cly[j]=v;
            trace[(size_t)i*(nb+1)+j]=(uint8_t)(mp|(xp<<3)|(yp<<4)|(lxp<<5)|(lyp<<6));
        }
        if (cm[nb]>best) {best=cm[nb];endi=i;endj=nb;}
        if (i==na) for (int j=1;j<=nb;++j) if (cm[j]>best) {
            best=cm[j];endi=na;endj=j;
        }
        pm.swap(cm);px.swap(cx);py.swap(cy);plx.swap(clx);ply.swap(cly);
    }
    vector<char> ops;
    for (int i=na;i>endi;--i) ops.push_back('A');
    for (int j=nb;j>endj;--j) ops.push_back('B');
    int i=endi,j=endj,state=0;
    while (i>0 && j>0) {
        uint8_t tr=trace[(size_t)i*(nb+1)+j];
        if (state==0) {ops.push_back('M');state=tr&7;--i;--j;}
        else if (state==1) {ops.push_back('A');state=(tr&(1<<3))?1:0;--i;}
        else if (state==2) {ops.push_back('B');state=(tr&(1<<4))?2:0;--j;}
        else if (state==3) {ops.push_back('A');state=(tr&(1<<5))?3:0;--i;}
        else {ops.push_back('B');state=(tr&(1<<6))?4:0;--j;}
    }
    while (i-->0) ops.push_back('A');
    while (j-->0) ops.push_back('B');
    std::reverse(ops.begin(),ops.end());
    Profile out; out.members=a.members;
    out.members.insert(out.members.end(),b.members.begin(),b.members.end());
    out.rows.assign(out.members.size(),string());
    for (auto& row:out.rows) row.reserve(ops.size());
    int ia=0,ib=0;
    for (char op:ops) {
        if (op=='M' || op=='A') { for (size_t r=0;r<a.rows.size();++r) out.rows[r].push_back(a.rows[r][ia]); ++ia; }
        else for (size_t r=0;r<a.rows.size();++r) out.rows[r].push_back('-');
        if (op=='M' || op=='B') { for (size_t r=0;r<b.rows.size();++r) out.rows[a.rows.size()+r].push_back(b.rows[r][ib]); ++ib; }
        else for (size_t r=0;r<b.rows.size();++r) out.rows[a.rows.size()+r].push_back('-');
    }
    return out;
}

struct TreeNode { int left=-1,right=-1; vector<int> leaves; };
static vector<TreeNode> build_tree(const vector<vector<float>>& leafdist) {
    int n=(int)leafdist.size(); vector<TreeNode> nodes(n);
    for (int i=0;i<n;++i) nodes[i].leaves={i};
    vector<int> active(n);std::iota(active.begin(),active.end(),0);
    while (active.size()>1) {
        float best=1e30f;int bi=0,bj=1;
        for (int x=0;x<(int)active.size();++x) for (int y=x+1;y<(int)active.size();++y) {
            const auto& ax=nodes[active[x]].leaves; const auto& ay=nodes[active[y]].leaves;
            double d=0; for (int i:ax) for (int j:ay) d+=leafdist[i][j];
            d/=ax.size()*ay.size();
            if (d<best) {best=(float)d;bi=x;bj=y;}
        }
        TreeNode z;z.left=active[bi];z.right=active[bj];z.leaves=nodes[z.left].leaves;
        z.leaves.insert(z.leaves.end(),nodes[z.right].leaves.begin(),nodes[z.right].leaves.end());
        int zi=(int)nodes.size();nodes.push_back(std::move(z));
        if (bi>bj) std::swap(bi,bj);
        active.erase(active.begin()+bj);active.erase(active.begin()+bi);active.push_back(zi);
    }
    return nodes;
}
static vector<TreeNode> build_tree_nj(const vector<vector<float>>& leafdist) {
    int n=(int)leafdist.size(),cap=2*n-1;vector<TreeNode> nodes(n);
    for(int i=0;i<n;++i)nodes[i].leaves={i};
    vector<vector<float>> d(cap,vector<float>(cap,0));
    for(int i=0;i<n;++i)for(int j=0;j<n;++j)d[i][j]=leafdist[i][j];
    vector<int> active(n);std::iota(active.begin(),active.end(),0);
    while(active.size()>1){
        int m=(int)active.size(),bi=0,bj=1;
        if(m>2){
            vector<double> r(m,0);for(int x=0;x<m;++x)for(int y=0;y<m;++y)r[x]+=d[active[x]][active[y]];
            double best=1e100;
            for(int x=0;x<m;++x)for(int y=x+1;y<m;++y){double q=(m-2)*d[active[x]][active[y]]-r[x]-r[y];if(q<best){best=q;bi=x;bj=y;}}
        }
        int li=active[bi],ri=active[bj];TreeNode z;z.left=li;z.right=ri;z.leaves=nodes[li].leaves;
        z.leaves.insert(z.leaves.end(),nodes[ri].leaves.begin(),nodes[ri].leaves.end());int zi=(int)nodes.size();nodes.push_back(std::move(z));
        for(int x:active)if(x!=li&&x!=ri)d[zi][x]=d[x][zi]=0.5f*(d[li][x]+d[ri][x]-d[li][ri]);
        if(bi>bj)std::swap(bi,bj);
        active.erase(active.begin()+bj);active.erase(active.begin()+bi);active.push_back(zi);
    }
    return nodes;
}
static Profile progressive(int node, const vector<TreeNode>& tree, const ConsistencyLibrary& lib) {
    if (tree[node].left<0) { int s=tree[node].leaves[0]; return {{s},{g_seq[s].seq}}; }
    Profile a=progressive(tree[node].left,tree,lib), b=progressive(tree[node].right,tree,lib);
    return align_profiles(a,b,lib);
}
static Profile progressive_ordered(const vector<vector<float>>& dist,const ConsistencyLibrary& lib) {
    int n=(int)g_seq.size();vector<size_t> lengths(n);for(int i=0;i<n;++i)lengths[i]=g_seq[i].seq.size();
    vector<size_t> sorted=lengths;std::nth_element(sorted.begin(),sorted.begin()+n/2,sorted.end());float median=(float)sorted[n/2];
    int first=0;double best=1e100;
    for(int i=0;i<n;++i){
        double central=0;for(int j=0;j<n;++j)central+=dist[i][j];central/=std::max(1,n-1);
        double lenPenalty=std::abs(std::log(std::max(1.0f,(float)lengths[i])/std::max(1.0f,median)));
        double value=central+0.35*lenPenalty;if(value<best){best=value;first=i;}
    }
    vector<char> used(n,0);used[first]=1;vector<int> chosen{first};Profile out{{first},{g_seq[first].seq}};
    while((int)chosen.size()<n){
        int pick=-1;best=1e100;
        for(int i=0;i<n;++i)if(!used[i]){
            float near=1e30f;for(int j:chosen)near=std::min(near,dist[i][j]);
            double lenPenalty=std::abs(std::log(std::max(1.0f,(float)lengths[i])/std::max(1.0f,median)));
            double value=near+0.30*lenPenalty;
            if(value<best){best=value;pick=i;}
        }
        Profile leaf{{pick},{g_seq[pick].seq}};out=align_profiles(out,leaf,lib);used[pick]=1;chosen.push_back(pick);
    }
    return out;
}
static Profile extract_profile(const Profile& p, const vector<char>& wanted, bool take) {
    Profile out;
    for (size_t r=0;r<p.rows.size();++r) if ((bool)wanted[p.members[r]]==take) {
        out.members.push_back(p.members[r]);out.rows.push_back(p.rows[r]);
    }
    if (out.rows.empty()) return out;
    vector<char> keep(p.width(),0);
    for (size_t c=0;c<p.width();++c) for (const string& row:out.rows) if (row[c]!='-') {keep[c]=1;break;}
    for (string& row:out.rows) { string q;q.reserve(row.size()); for (size_t c=0;c<row.size();++c) if (keep[c]) q.push_back(row[c]); row.swap(q); }
    return out;
}
static double objective(const Profile& p, const ConsistencyLibrary& lib) {
    double total=0; int nr=(int)p.rows.size(), w=(int)p.width();
    for (int x=0;x<nr;++x) for (int y=x+1;y<nr;++y) {
        const string& a=p.rows[x]; const string& b=p.rows[y];
        int lastBoth=-1; for (int c=w-1;c>=0;--c) if (a[c]!='-' && b[c]!='-') {lastBoth=c;break;}
        int state=0,pa=0,pb=0;
        for (int c=0;c<w;++c) {
            bool ra=a[c]!='-',rb=b[c]!='-';
            if (ra&&rb) {
                total+=sub_score(a[c],b[c]);
                if (lib.enabled) {
                    const auto& es=lib.lib[(size_t)p.members[x]*lib.n+p.members[y]].at[pa];
                    for (const auto& e:es) if (e.pos==pb) total+=7.0*e.weight;
                }
                state=0;
            } else if (c<lastBoth && (ra||rb)) {
                int ns=ra?1:2; total+=(state==ns?-0.48:-5.85); state=ns;
            }
            pa+=ra;pb+=rb;
        }
    }
    return total/std::max(1,nr*(nr-1)/2);
}
static Profile refine(Profile cur, const vector<TreeNode>& tree,
                      const vector<vector<float>>& dist, const ConsistencyLibrary& lib) {
    int n=(int)g_seq.size(); struct Candidate { vector<int> set; float balance; };
    vector<Candidate> candidates;
    for (int z=n;z<(int)tree.size()-1;++z) { int k=(int)tree[z].leaves.size(); if(k>0&&k<n)candidates.push_back({tree[z].leaves,(float)std::min(k,n-k)}); }
    vector<std::pair<float,int>> isolated;
    for(int i=0;i<n;++i){float s=0;for(int j=0;j<n;++j)s+=dist[i][j];isolated.push_back({s/std::max(1,n-1),i});}
    std::sort(isolated.rbegin(),isolated.rend());
    int orphanCount=std::min(n,n>42?14:4);
    for(int q=0;q<orphanCount;++q)candidates.push_back({{isolated[q].second},(float)(n+orphanCount-q)});
    std::stable_sort(candidates.begin(),candidates.end(),[](const Candidate&a,const Candidate&b){return a.balance>b.balance;});
    int limit=n>80?0:(n<=16?10:(n<=42?7:3));
    if(!lib.enabled&&g_long_gaps)limit=std::min(limit,2);
    if(!limit)return cur;
    double old=objective(cur,lib);
    size_t maxWidth=cur.width()+std::max<size_t>(8,cur.width()/10);
    for(int q=0;q<(int)candidates.size()&&q<limit;++q){
        vector<char> mark(n,0);for(int x:candidates[q].set)mark[x]=1;
        Profile a=extract_profile(cur,mark,true),b=extract_profile(cur,mark,false);
        if(a.rows.empty()||b.rows.empty())continue;
        Profile trial=align_profiles(a,b,lib);double now=objective(trial,lib);
        if(trial.width()<=maxWidth && now+1e-5>=old){cur=std::move(trial);old=now;}
    }
    return cur;
}
static void validate_and_write(const Profile& p, const string& path) {
    int n=(int)g_seq.size(); if((int)p.rows.size()!=n)throw std::runtime_error("internal sequence-count error");
    vector<const string*> row(n,nullptr);for(size_t r=0;r<p.rows.size();++r)row[p.members[r]]=&p.rows[r];
    size_t width=p.width(); std::ofstream out(path);if(!out)throw std::runtime_error("cannot open output: "+path);
    for(int i=0;i<n;++i){
        if(!row[i]||row[i]->size()!=width)throw std::runtime_error("internal ragged alignment");
        string ungapped;for(char c:*row[i])if(c!='-')ungapped.push_back(c);
        if(ungapped!=g_seq[i].seq)throw std::runtime_error("internal residue-integrity error");
        out<<'>'<<g_seq[i].name<<'\n'<<*row[i]<<'\n';
    }
}

int main(int argc,char** argv) {
    try {
        if(argc!=4)throw std::runtime_error("usage: proalign in.fasta out.afa threads");
        int threads=std::max(1,std::stoi(argv[3]));
#ifdef _OPENMP
        omp_set_num_threads(threads);
#endif
        g_seq=read_fasta(argv[1]); int n=(int)g_seq.size();
        vector<size_t> familyLengths;for(const auto&s:g_seq)familyLengths.push_back(s.seq.size());
        std::sort(familyLengths.begin(),familyLengths.end());size_t medianLength=familyLengths[n/2],maxLength=familyLengths.back();
        g_long_gaps=maxLength>medianLength+150&&maxLength*10>medianLength*17;
        g_internal_inserts=(g_long_gaps&&n>4)||detect_internal_inserts(medianLength);
        if(n==1){Profile p{{0},{g_seq[0].seq}};validate_and_write(p,argv[2]);return 0;}
        ConsistencyLibrary library;library.build(threads);
        vector<vector<float>> kv(n);for(int i=0;i<n;++i)kv[i]=kmer_vector(g_seq[i].seq);
        vector<vector<float>> dist(n,vector<float>(n,0));
        for(int i=0;i<n;++i)for(int j=i+1;j<n;++j){
            double dot=0,aa=0,bb=0;for(int k=0;k<512;++k){dot+=kv[i][k]*kv[j][k];aa+=kv[i][k]*kv[i][k];bb+=kv[j][k]*kv[j][k];}
            float dk=1.0f-(float)(dot/std::sqrt(std::max(1e-12,aa*bb))),d=dk;
            if(library.enabled){
                const auto&m=library.maps[(size_t)i*n+j];float ai=std::max(0.0f,(m.identity-0.045f)/0.955f),ap=std::max(0.0f,(m.positive-0.20f)/0.80f);
                float sim=std::sqrt(std::min(1.0f,m.coverage))*(0.72f*ai+0.28f*ap);d=0.64f*(1.0f-sim)+0.36f*dk;
            }
            dist[i][j]=dist[j][i]=d;
        }
        g_dist=dist;
        if(n>42||!library.enabled){
            auto treeLarge=build_tree_nj(dist);Profile result=progressive_ordered(dist,library);
            result=refine(std::move(result),treeLarge,dist,library);
            validate_and_write(result,argv[2]);return 0;
        }
        auto tree=build_tree(dist);Profile result=progressive((int)tree.size()-1,tree,library);
        result=refine(std::move(result),tree,dist,library);
        auto tree2=build_tree_nj(dist);Profile alternative=progressive((int)tree2.size()-1,tree2,library);
        alternative=refine(std::move(alternative),tree2,dist,library);
        Profile consensus;
        if(library.enabled){
            augment_consensus(library,result,alternative);
            consensus=progressive((int)tree2.size()-1,tree2,library);
            consensus=refine(std::move(consensus),tree2,dist,library);
        }
        result=std::move(consensus);
        validate_and_write(result,argv[2]);return 0;
    }catch(const std::exception&e){std::cerr<<"proalign: "<<e.what()<<'\n';return 1;}
}
