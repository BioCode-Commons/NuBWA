// Optional cell-by-cell oracle used only by the paired-kernel test build.
#include <vector>
struct Pair8Cell { int row,col; uint16_t v[4][32]; };
struct Pair8Snapshot { int row; std::vector<uint16_t> h,f; };
static std::vector<Pair8Cell> pair8_cells[2];
static std::vector<Pair8Snapshot> pair8_rows[2];
static size_t pair8_ci[2],pair8_ri[2];
static int pair8_record=-1;
static unsigned long pair8_checked=0,pair8_rows_checked=0;
int pair8_trace_row;
void pair8_trace_cell(int j, __m512i e, __m512i h, __m512i f, __m512i oldh) {
    if(pair8_record<0)return;
    Pair8Cell c; c.row=pair8_trace_row;c.col=j;
    _mm512_storeu_si512(c.v[0],e);_mm512_storeu_si512(c.v[1],h);
    _mm512_storeu_si512(c.v[2],f);_mm512_storeu_si512(c.v[3],oldh);
    pair8_cells[pair8_record].push_back(c);
}
void pair8_trace_snapshot(int row,int nc,const int16_t *h,const int16_t *f) {
    if(pair8_record<0)return;
    Pair8Snapshot s; s.row=row;s.h.assign(h,h+32*(nc+1));s.f.assign(f,f+32*(nc+1));
    pair8_rows[pair8_record].push_back(std::move(s));
}
static int pair8_check_row;
static bool pair8_check=false;

extern "C" void bsw_pair8_test_trace_record(int half) {
    pair8_cells[half].clear();
    pair8_rows[half].clear();
    pair8_ci[half] = pair8_ri[half] = 0;
    pair8_record = half;
}

extern "C" void bsw_pair8_test_trace_start() {
    pair8_record = -1;
    pair8_check = true;
}

extern "C" void bsw_pair8_test_trace_finish() {
    pair8_check = false;
    for (int half = 0; half < 2; ++half)
        if (pair8_ci[half] != pair8_cells[half].size() || pair8_ri[half] != pair8_rows[half].size())
            abort();
}

extern "C" void bsw_pair8_test_trace_totals() {
    printf("Oracle cell vectors %lu, row snapshots %lu\n", pair8_checked, pair8_rows_checked);
}

static void pair8_check_cell(int j,__mmask64 active,__m512i e,__m512i h,__m512i f,__m512i oldh) {
    if(!pair8_check)return;
    alignas(64) uint8_t v[4][64];
    _mm512_store_si512(v[0],e);_mm512_store_si512(v[1],h);
    _mm512_store_si512(v[2],f);_mm512_store_si512(v[3],oldh);
    for(int g=0;g<2;++g)if(active&(uint64_t(1)<<(32*g))) {
        if(pair8_ci[g]>=pair8_cells[g].size()) {fprintf(stderr,"extra paired cell\n");abort();}
        auto &c=pair8_cells[g][pair8_ci[g]++];
        if(c.row!=pair8_check_row || c.col!=j){fprintf(stderr,"cell order differs\n");abort();}
        for(int k=0;k<4;++k)for(int l=0;l<32;++l)
            if(c.v[k][l]!=v[k][32*g+l]) {
                fprintf(stderr,"cell mismatch row %d col %d half %d lane %d state %d: %u != %u\n",
                        c.row,j,g,l,k,v[k][32*g+l],c.v[k][l]);abort();
            }
        ++pair8_checked;
    }
}
static void pair8_check_snapshot(int row,int nc,int g,const uint8_t *h,const uint8_t *f) {
    if(!pair8_check)return;
    if(pair8_ri[g]>=pair8_rows[g].size()){fprintf(stderr,"extra paired row\n");abort();}
    auto &s=pair8_rows[g][pair8_ri[g]++];
    if(s.row!=row || s.h.size()!=size_t(32*(nc+1))){fprintf(stderr,"row shape differs\n");abort();}
    for(int j=0;j<=nc;++j)for(int l=0;l<32;++l)
        if(s.h[32*j+l]!=h[64*j+32*g+l] || s.f[32*j+l]!=f[64*j+32*g+l]) {
            fprintf(stderr,"row state mismatch row %d col %d half %d lane %d\n",row,j,g,l);abort();
        }
    ++pair8_rows_checked;
}
