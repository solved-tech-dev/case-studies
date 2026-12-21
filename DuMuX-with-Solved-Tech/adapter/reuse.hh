#pragma once
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace bench {
// Only a byte-stable CSR pattern is supported by these five fixed meshes.
// An unchanged RHS is never required. Any changed FP64 coefficient triggers
// a numerical refresh, even if the change is smaller than the solver tolerance.
enum Action : int { Build, Update, Reuse };
struct ReuseAudit {
    std::vector<int> offsets, columns;
    std::vector<double> previous;
    std::ostringstream records;
    int index=0, changed=0;
    double maxDelta=0;
    Action action=Build;
    ReuseAudit() {
        records << std::setprecision(17)
                << "system,action,changed_entries,max_abs_change,build_calls,update_calls,amg_calls\n";
    }
    Action inspect(int n,int nz,const int* ia,const int* ja,const double* a) {
        ++index;
        changed=0; maxDelta=0;
        if (index==1) {
            offsets.assign(ia,ia+n+1);
            columns.assign(ja,ja+nz);
            previous.assign(a,a+nz);
            for(double x:previous) if(!std::isfinite(x)) throw std::runtime_error("nonfinite initial matrix");
            return action=Build;
        }
        if(offsets.size()!=size_t(n)+1 || columns.size()!=size_t(nz)
            || !std::equal(offsets.begin(),offsets.end(),ia)
            || !std::equal(columns.begin(),columns.end(),ja))
            throw std::runtime_error("CSR pattern changed on fixed mesh");
        for (int i=0;i<nz;++i) {
            if (!std::isfinite(a[i])) throw std::runtime_error("nonfinite matrix coefficient");
            if (previous[i]!=a[i]) {
                ++changed;
                maxDelta=std::max(maxDelta,std::abs(previous[i]-a[i]));
                previous[i]=a[i];
            }
        }
        return action=changed ? Update : Reuse;
    }
    void record(int builds,int updates,int calls) {
        if (builds!=(action==Build) || updates!=(action==Update))
            throw std::runtime_error("unexpected preconditioner setup or update count");
        const char* name=action==Build?"build":(action==Update?"update":"reuse");
        records<<index<<','<<name<<','<<changed<<','<<maxDelta<<','<<builds<<','<<updates<<','<<calls<<'\n';
    }
    void dump() const { std::ofstream("reuse.csv")<<records.str(); }
};
}
