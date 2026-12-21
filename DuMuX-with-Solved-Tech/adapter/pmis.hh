// One BoomerAMG V-cycle per DUNE flexible GMRES application.
struct CountAMG final : Dune::Preconditioner<V,V> {
    Partition& p;
    HYPRE_Solver solver{};
    HYPRE_IJMatrix ij{};
    HYPRE_ParCSRMatrix a{};
    HYPRE_ParVector b{},x{};
    Ints rows,cols,width;
    int calls=0;
    static void check(int e){if(e) throw std::runtime_error("HYPRE status "+std::to_string(e));}
    void fill(){
        check(HYPRE_IJMatrixInitialize(ij));
        check(HYPRE_IJMatrixSetValues(ij,p.owned,width.data(),rows.data(),cols.data(),p.localA.data()));
        check(HYPRE_IJMatrixAssemble(ij));
        check(HYPRE_IJMatrixGetObject(ij,(void**)&a));
    }
    explicit CountAMG(Partition& part):p(part){
        int first=p.roff[rank], last=first+p.owned-1;
        rows.resize(p.owned);std::iota(rows.begin(),rows.end(),first);
        Ints map(p.n);
        MPI_Allgatherv(p.gid.data(),p.owned,MPI_INT,map.data(),p.lengths.data(),p.roff.data(),MPI_INT,WORLD);
        Ints inverse(p.n);
        for(int i=0;i<p.n;++i)inverse[map[i]]=i;
        for(int c:p.column)cols.push_back(inverse[p.gid[c]]);
        for(int i=0;i<p.owned;++i)width.push_back(p.offset[i+1]-p.offset[i]);
        check(HYPRE_IJMatrixCreate(WORLD,first,last,first,last,&ij));
        check(HYPRE_IJMatrixSetObjectType(ij,HYPRE_PARCSR));
        check(HYPRE_IJMatrixSetRowSizes(ij,width.data()));
        fill();
        HYPRE_BigInt range[]={first,last+1};
        for(auto v:{&b,&x}){
            check(HYPRE_ParVectorCreate(WORLD,p.n,range,v));
            check(HYPRE_ParVectorInitialize(*v));
        }
        check(HYPRE_BoomerAMGCreate(&solver));
        check(HYPRE_BoomerAMGSetCoarsenType(solver,8));
        check(HYPRE_BoomerAMGSetAggNumLevels(solver,0));
        check(HYPRE_BoomerAMGSetInterpType(solver,6));
        check(HYPRE_BoomerAMGSetMaxLevels(solver,100));
        check(HYPRE_BoomerAMGSetRelaxType(solver,6));
        check(HYPRE_BoomerAMGSetCycleRelaxType(solver,6,3));
        check(HYPRE_BoomerAMGSetRelaxOrder(solver,0));
        check(HYPRE_BoomerAMGSetNumSweeps(solver,1));
        check(HYPRE_BoomerAMGSetMaxIter(solver,1));
        check(HYPRE_BoomerAMGSetTol(solver,0));
        check(HYPRE_BoomerAMGSetup(solver,a,b,x));
    }
    auto data()const{return (hypre_ParAMGData*)solver;}
    int levels()const{return hypre_ParAMGDataNumLevels(data());}
    void recalculateHierarchy(){
        // Keep PMIS and interpolation fixed. Rebuild every A_c=P^T A P.
        fill();
        auto A=hypre_ParAMGDataAArray(data());
        auto P=hypre_ParAMGDataPArray(data());
        require(A[0]==(hypre_ParCSRMatrix*)a,"matrix replaced");
        for(int l=1;l<levels();++l){
            hypre_ParCSRMatrix* next=nullptr;
            check(hypre_BoomerAMGBuildCoarseOperatorKT(P[l-1],A[l-1],P[l-1],0,&next));
            if(!hypre_ParCSRMatrixCommPkg(next))check(hypre_MatvecCommPkgCreate(next));
            hypre_ParCSRMatrixDestroy(A[l]); A[l]=next;
        }
    }
    void pre(V&,V&)override{}
    void post(V&)override{}
    Dune::SolverCategory::Category category()const override{return Dune::SolverCategory::overlapping;}
    void apply(V& z,const V& r)override{
        ++calls;
        auto local=[](HYPRE_ParVector v){return hypre_VectorData(hypre_ParVectorLocalVector((hypre_ParVector*)v));};
        for(int i=0;i<p.owned;++i)local(b)[i]=r[i][0];
        check(HYPRE_ParVectorSetConstantValues(x,0));
        check(HYPRE_BoomerAMGSolve(solver,a,b,x));
        for(int i=0;i<p.owned;++i)z[i][0]=local(x)[i];
        p.comm.copyOwnerToAll(z,z);
    }
    ~CountAMG(){
        HYPRE_BoomerAMGDestroy(solver);
        HYPRE_ParVectorDestroy(b);HYPRE_ParVectorDestroy(x);
        HYPRE_IJMatrixDestroy(ij);
    }
};
