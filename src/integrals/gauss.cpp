#include "gauss.h"

#define RHO_ZERO 1.e-12
#define RDEN 1.e-20
#define pr_inc 65



//eval_gh: check factor of sqrt(2)?


void eval_vghd(int gsa, double* grid, double* val, int n, int l, double norm, double zt)
{
  int gsa6 = 6*gsa;

  if (l>5) { printf("\n ERROR: l>6 in eval_vgh \n"); exit(-1); }

  double nph = l+0.5;
  double normf = 0.25*PI*PI*norm/zt;
  //double normf = 0.5*norm/zt; //this norm gives A matrix same as eri_2c
  normf *= tgamma(nph);

 #pragma acc parallel loop present(grid[0:gsa6],val[0:gsa])
  for (int j=0;j<gsa;j++)
  {
    double r = grid[6*j+3];
    double zr2 = zt*r*r;

    double Fn = pow(zr2,-nph)*igam(nph,zr2);
    val[j] = normf*Fn;
  }

  return;
}

//CPMZ update this to work with MO basis
void gen_4cj_overlap(double* ol4j, int nrad, int nang, double* ang_g, double* ang_w,
                     int natoms, int* atno, double* coords, vector<vector<double> > basis, int prl)
{
  if (prl>-1) printf(" TESTING: gen_4cj_overlap \n");

  int gs = nrad*nang;
  int gsa = gs*natoms;
  int gsa3 = gsa*3;
  int gsa6 = gsa*6;

  int N = basis.size();
  int N2 = N*N;
  int N3 = N2*N;
  int N4 = N3*N;

  int* n2i = new int[natoms];
  int imaxN = get_imax_n2i(natoms,N,basis,n2i);

  int iN = N;
  double* val0 = new double[gsa];
  double* val0p = new double[gsa3];
  double** val1  = new double*[iN];
  double** val1p = new double*[iN];
  for (int i=0;i<iN;i++)
    val1[i]  = new double[gsa];
  for (int i=0;i<iN;i++)
    val1p[i] = new double[gsa3];

  double* grid = new double[gsa6];
  double* wt = new double[gsa];
  double* grid1 = new double[gsa6];
  #pragma acc enter data create(grid[0:gsa6],wt[0:gsa],grid1[0:gsa6])

  #pragma acc enter data copyin(ang_g[0:3*nang],ang_w[0:nang])
  get_becke_grid_full(natoms,atno,coords,nrad,nang,ang_g,ang_w,6,grid,wt);
  #pragma acc exit data delete(ang_g[0:3*nang],ang_w[0:nang])

  #pragma acc enter data create(val0[0:gsa],val1[0:iN][0:gsa])
  #pragma acc enter data create(val0p[0:gsa3],val1p[0:iN][0:gsa3])

  for (size_t j=0;j<N2*N2;j++)
    ol4j[j] = 0.;

  #pragma acc parallel loop collapse(2) present(val1[0:iN][0:gsa])
  for (int i1=0;i1<N;i1++)
  for (int j=0;j<gsa;j++)
    val1[i1][j] = 0.;

  #pragma acc parallel loop collapse(2) present(val1p[0:iN][0:gsa3])
  for (int i1=0;i1<N;i1++)
  for (int j=0;j<gsa3;j++)
    val1p[i1][j] = 0.;

  const int ig = 10;

  for (int m=0;m<natoms;m++)
  {
   //working on this block of the matrix
    int s1 = 0; if (m>0) s1 = n2i[m-1]; int s2 = n2i[m];

    double A1 = coords[3*m+0]; double B1 = coords[3*m+1]; double C1 = coords[3*m+2];

    copy_grid(gsa,grid1,grid);
    recenter_grid_zero(gsa,grid1,-A1,-B1,-C1);

    for (int i1=s1;i1<s2;i1++)
    {
      vector<double> basis1 = basis[i1];
      int l1 = basis1[1]; int m1 = basis1[2]; int ng = basis1[3];
      int in = ig + ng; //index to find norm

      double* valm = val1[i1];
      double* valmp = val1p[i1];
      for (int j=0;j<ng;j++)
      {
        double zeta1 = basis1[ig+j]; double norm1 = basis1[in+j];

        eval_ghd(gsa,grid1,val0,l1,m1,norm1,zeta1);

       #pragma acc parallel loop present(val0[0:gsa],valm[0:gsa])
        for (int k=0;k<gsa;k++)
          valm[k] += val0[k];

        eval_pd_gh(gsa,grid1,val0p,l1+1,l1,m1,norm1,zeta1);

       #pragma acc parallel loop present(val0p[0:gsa3],valmp[0:gsa3])
        for (int k=0;k<gsa3;k++)
          valmp[k] += val0p[k];
      }

    } //loop i1 over basis
  } //loop m over natoms

 //compute all
  for (int i1=0;i1<N;i1++)
  for (int i2=0;i2<N;i2++)
  {
    double* valm = val1[i1];
    double* valnp = val1p[i2];
    if (i2==0 && N>20 && i1%2) printf(" . ");

    for (int i3=0;i3<N;i3++)
    for (int i4=0;i4<N;i4++)
    {
      int ind = i1*N3+i2*N2+i3*N+i4;

      double* valp = val1[i3];
      double* valqp = val1p[i4];

      double vtx = 0.; double vty = 0.; double vtz = 0.;
     #pragma acc parallel loop present(valm[0:gsa],valnp[0:gsa3],valp[0:gsa],valqp[0:gsa3]) reduction(+:vtx,vty,vtz)
      for (int j=0;j<gsa;j++)
      {
        double v10 = valm[j]*valp[j];
        double v1x = valnp[3*j+0]*valqp[3*j+0];
        double v1y = valnp[3*j+1]*valqp[3*j+1];
        double v1z = valnp[3*j+2]*valqp[3*j+2];

        vtx += v10*v1x;
        vty += v10*v1y;
        vtz += v10*v1z;
      }

      ol4j[ind] = vtx;
      ol4j[N4+ind] = vty;
      ol4j[2*N4+ind] = vtz;
    }
  }

  #pragma acc exit data delete(grid[0:gsa6],wt[0:gsa],grid1[0:gsa6])
  #pragma acc exit data delete(val0[0:gsa],val1[0:iN][0:gsa])
  #pragma acc exit data delete(val0p[0:gsa3],val1p[0:iN][0:gsa3])

  delete [] grid;
  delete [] wt;
  delete [] grid1;
  delete [] n2i;

  for (int i=0;i<iN;i++)
    delete [] val1[i];
  delete [] val1;
  for (int i=0;i<iN;i++)
    delete [] val1p[i];
  delete [] val1p;

  delete [] val0;
  delete [] val0p;

  return;
}

void wf_to_grid_gh(bool divide_by_rho, bool calc_rho, int natoms, int* atno, double* coords, vector<vector<double> > basis,
                   double* Pao, double* gfao, int gs, double* grid, double* wt,
                   double* rho, double* gf, double* Td, double* TL, int prl)
{
  if (prl>1) printf("  wf_to_grid_gh \n");

  int gsa = gs*natoms;
  int gsa3 = gsa*3;
  int gsa6 = gsa*6;

  bool need_g = 1;
  if (Td==NULL) need_g = 0;
  bool need_gf = 1;
  if (gf==NULL || gfao==NULL) need_gf = 0;
  bool need_L = 1;
  if (TL==NULL) need_L = 0;

  int N = basis.size();
  int N2 = N*N;

  if (prl>1)
  {
    printf("\n Pao: \n");
    print_square(N,Pao);
  }

  int* n2i = new int[natoms];
  int imaxN = get_imax_n2i(natoms,N,basis,n2i);

  int iN = imaxN;
  double* val0 = new double[gsa];
  double* val0p = new double[gsa3];
  double** val1  = new double*[iN];
  double** val1p = new double*[iN];
  double** val1L = new double*[iN];
  for (int i=0;i<iN;i++)
    val1[i]  = new double[gsa];
  if (need_g)
  for (int i=0;i<iN;i++)
    val1p[i] = new double[gsa3];
  if (need_L)
  for (int i=0;i<iN;i++)
    val1L[i] = new double[gsa];

  double** val2 = new double*[iN];
  double** val2p = new double*[iN];
  double** val2L = new double*[iN];
  for (int i=0;i<iN;i++)
    val2[i] = new double[gsa];
  if (need_g)
  for (int i=0;i<iN;i++)
    val2p[i] = new double[gsa3];
  if (need_L)
  for (int i=0;i<iN;i++)
    val2L[i] = new double[gsa];

  double* grid1 = new double[gsa6];
  double* grid2 = new double[gsa6];

  #pragma acc enter data create(grid1[0:gsa6],grid2[0:gsa6])
  #pragma acc enter data create(val0[0:gsa],val0p[0:gsa3],val1[0:iN][0:gsa],val2[0:iN][0:gsa])
  if (need_g)
  {
    #pragma acc enter data create(val1p[0:iN][0:gsa3],val2p[0:iN][0:gsa3])
  }
  if (need_L)
  {
    #pragma acc enter data create(val1L[0:iN][0:gsa],val2L[0:iN][0:gsa])
  }

  if (calc_rho)
  #pragma acc parallel loop present(rho[0:gsa])
  for (int j=0;j<gsa;j++)
    rho[j] = 0.;

  if (need_gf)
  #pragma acc parallel loop present(gf[0:gsa])
  for (int j=0;j<gsa;j++)
    gf[j] = 0.;

  if (need_g)
  #pragma acc parallel loop present(Td[0:gsa])
  for (int j=0;j<gsa;j++)
    Td[j] = 0.;

  if (need_L)
  #pragma acc parallel loop present(TL[0:gsa])
  for (int j=0;j<gsa;j++)
    TL[j] = 0.;

  const int ig = 10;

  for (int m=0;m<natoms;m++)
  {
   //working on this block of the matrix
    int s1 = 0; if (m>0) s1 = n2i[m-1]; int s2 = n2i[m];

    //double Z1 = (double)atno[m];
    double A1 = coords[3*m+0]; double B1 = coords[3*m+1]; double C1 = coords[3*m+2];

    copy_grid(gsa,grid1,grid);
    recenter_grid_zero(gsa,grid1,-A1,-B1,-C1);

    #pragma acc parallel loop collapse(2) present(val1[0:iN][0:gsa])
    for (int i1=0;i1<s2-s1;i1++)
    for (int j=0;j<gsa;j++)
      val1[i1][j] = 0.;

    if (need_g)
    #pragma acc parallel loop collapse(2) present(val1p[0:iN][0:gsa3])
    for (int i1=0;i1<s2-s1;i1++)
    for (int j=0;j<gsa3;j++)
      val1p[i1][j] = 0.;

    if (need_L)
    #pragma acc parallel loop collapse(2) present(val1L[0:iN][0:gsa])
    for (int i1=0;i1<s2-s1;i1++)
    for (int j=0;j<gsa;j++)
      val1L[i1][j] = 0.;

    for (int i1=s1;i1<s2;i1++)
    {
      int ii1 = i1-s1;
      vector<double> basis1 = basis[i1];
      int l1 = basis1[1]; int m1 = basis1[2]; int ng = basis1[3];
      int in = ig + ng; //index to find norm

      double* valm = val1[ii1];
      double* valmp = val1p[ii1];
      double* valml = val1L[ii1];
      for (int j=0;j<ng;j++)
      {
        double zeta1 = basis1[ig+j]; double norm1 = basis1[in+j];

        eval_ghd(gsa,grid1,val0,l1,m1,norm1,zeta1);

       #pragma acc parallel loop present(val0[0:gsa],valm[0:gsa])
        for (int k=0;k<gsa;k++)
          valm[k] += val0[k];

        if (need_g)
        {
          eval_pd_gh(gsa,grid1,val0p,l1+1,l1,m1,norm1,zeta1);

         #pragma acc parallel loop present(val0p[0:gsa3],valmp[0:gsa3])
          for (int k=0;k<gsa3;k++)
            valmp[k] += val0p[k];
        }

        if (need_L)
        {
          eval_ghd_ke(gsa,grid1,val0p,l1+1,l1,1.,zeta1);

         #pragma acc parallel loop present(val0[0:gsa],val0p[0:gsa3],valml[0:gsa])
          for (int k=0;k<gsa;k++)
            valml[k] += val0[k]*val0p[k];
        }
      }

    }

   //compute all
    for (int i1=s1;i1<s2;i1++)
    {
      int ii1 = i1-s1;
      double* valm = val1[ii1];
      double* valmp = val1p[ii1];
      double* valml = val1L[ii1];

      for (int i2=s1;i2<s2;i2++)
      {
        int ii2 = i2-s1;
        double* valn = val1[ii2];
        double* valnp = val1p[ii2];
        double* valnl = val1L[ii2];

        double d12 = Pao[i1*N+i2];

        if (calc_rho)
       #pragma acc parallel loop present(rho[0:gsa],valm[0:gsa],valn[0:gsa])
        for (int j=0;j<gsa;j++)
          rho[j] += d12*valm[j]*valn[j];

        if (need_g)
       #pragma acc parallel loop present(Td[0:gsa],valmp[0:gsa3],valnp[0:gsa3])
        for (int j=0;j<gsa;j++)
          Td[j] += d12*(valmp[3*j+0]*valnp[3*j+0] + valmp[3*j+1]*valnp[3*j+1] + valmp[3*j+2]*valnp[3*j+2]);

        if (need_L)
       #pragma acc parallel loop present(TL[0:gsa],valm[0:gsa],valn[0:gsa],valml[0:gsa],valnl[0:gsa])
        for (int j=0;j<gsa;j++)
          TL[j] += 0.5*d12*(valml[j]*valn[j]+valm[j]*valnl[j]);

        if (need_gf)
        {
          double g12 = gfao[i1*N+i2];
         #pragma acc parallel loop present(gf[0:gsa],valm[0:gsa],valn[0:gsa])
          for (int j=0;j<gsa;j++)
            gf[j] += g12*valm[j]*valn[j];
        }
      }
    }

    for (int n=0;n<natoms;n++)
    if (m!=n)
    {
     //working on this block of the matrix
      int s3 = 0; if (n>0) s3 = n2i[n-1]; int s4 = n2i[n];

      //double Z2 = (double)atno[n];
      double A2 = coords[3*n+0]; double B2 = coords[3*n+1]; double C2 = coords[3*n+2];

      copy_grid(gsa,grid2,grid);
      recenter_grid_zero(gsa,grid2,-A2,-B2,-C2);

      #pragma acc parallel loop collapse(2) present(val2[0:iN][0:gsa])
      for (int i1=0;i1<s4-s3;i1++)
      for (int j=0;j<gsa;j++)
        val2[i1][j] = 0.;

      if (need_g)
      #pragma acc parallel loop collapse(2) present(val2p[0:iN][0:gsa3])
      for (int i1=0;i1<s4-s3;i1++)
      for (int j=0;j<gsa3;j++)
        val2p[i1][j] = 0.;

      if (need_L)
      #pragma acc parallel loop collapse(2) present(val2L[0:iN][0:gsa])
      for (int i1=0;i1<s4-s3;i1++)
      for (int j=0;j<gsa;j++)
        val2L[i1][j] = 0.;

      for (int i1=s3;i1<s4;i1++)
      {
        int ii1 = i1-s3;
        vector<double> basis2 = basis[i1];
        int l2 = basis2[1]; int m2 = basis2[2]; int ng = basis2[3];
        int in = ig + ng; //index to find norm

        double* valm = val2[ii1];
        double* valmp = val2p[ii1];
        double* valml = val2L[ii1];
        for (int j=0;j<ng;j++)
        {
          double zeta2 = basis2[ig+j]; double norm2 = basis2[in+j];

          eval_ghd(gsa,grid2,val0,l2,m2,norm2,zeta2);

         #pragma acc parallel loop present(val0[0:gsa],valm[0:gsa])
          for (int k=0;k<gsa;k++)
            valm[k] += val0[k];

          if (need_g)
          {
            eval_pd_gh(gsa,grid2,val0p,l2+1,l2,m2,norm2,zeta2);

           #pragma acc parallel loop present(val0p[0:gsa3],valmp[0:gsa3])
            for (int k=0;k<gsa3;k++)
              valmp[k] += val0p[k];
          }

          if (need_L)
          {
            eval_ghd_ke(gsa,grid2,val0p,l2+1,l2,1.,zeta2);

           #pragma acc parallel loop present(val0[0:gsa],val0p[0:gsa],valml[0:gsa])
            for (int k=0;k<gsa;k++)
              valml[k] += val0[k]*val0p[k];
          }
        }

      }

     //compute all
      for (int i1=s1;i1<s2;i1++)
      {
        int ii1 = i1-s1;
        double* valm = val1[ii1];
        double* valmp = val1p[ii1];
        double* valml = val1L[ii1];

        for (int i2=s3;i2<s4;i2++)
        {
          int ii2 = i2-s3;
          double* valn = val2[ii2];
          double* valnp = val2p[ii2];
          double* valnl = val2L[ii2];

          double d12 = Pao[i1*N+i2];

          if (calc_rho)
         #pragma acc parallel loop present(rho[0:gsa],valm[0:gsa],valn[0:gsa])
          for (int j=0;j<gsa;j++)
            rho[j] += d12*valm[j]*valn[j];

          if (need_g)
         #pragma acc parallel loop present(Td[0:gsa],valmp[0:gsa3],valnp[0:gsa3])
          for (int j=0;j<gsa;j++)
            Td[j] += d12*(valmp[3*j+0]*valnp[3*j+0] + valmp[3*j+1]*valnp[3*j+1] + valmp[3*j+2]*valnp[3*j+2]);

          if (need_L)
         #pragma acc parallel loop present(TL[0:gsa],valm[0:gsa],valn[0:gsa],valml[0:gsa],valnl[0:gsa])
          for (int j=0;j<gsa;j++)
            TL[j] += 0.5*d12*(valml[j]*valn[j]+valm[j]*valnl[j]);

          if (need_gf)
          {
            double g12 = gfao[i1*N+i2];
           #pragma acc parallel loop present(gf[0:gsa],valm[0:gsa],valn[0:gsa])
            for (int j=0;j<gsa;j++)
              gf[j] += g12*valm[j]*valn[j];
          }
        }
      }
    }

  }

  if (prl>0 || calc_rho)
  if (rho!=NULL)
  {
    double dtot = 0.;
   #pragma acc parallel loop present(rho[0:gsa],wt[0:gsa])
    for (int j=0;j<gsa;j++)
      dtot += rho[j]*wt[j];
    printf("  integrated density: %9.6f \n",dtot);
  }

  if (need_g)
  #pragma acc parallel loop present(Td[0:gsa])
  for (int j=0;j<gsa;j++)
    Td[j] *= 0.5;

  if (need_L)
  #pragma acc parallel loop present(TL[0:gsa])
  for (int j=0;j<gsa;j++)
    TL[j] *= -0.5;

  if (divide_by_rho)
  {
    const double den = 1.e-30;

    if (need_g)
    #pragma acc parallel loop present(Td[0:gsa],rho[0:gsa])
    for (int j=0;j<gsa;j++)
      Td[j] /= (rho[j]+den);

    if (need_L)
    #pragma acc parallel loop present(TL[0:gsa],rho[0:gsa])
    for (int j=0;j<gsa;j++)
      TL[j] /= (rho[j]+den);

    if (need_gf)
    #pragma acc parallel loop present(gf[0:gsa],rho[0:gsa])
    for (int j=0;j<gsa;j++)
      gf[j] /= (rho[j]+den);
  }

  if (prl>2 && gsa<10000)
  {
    #pragma acc update self(gf[0:gsa])
    printf("\n gf: \n");
    print_vec(gsa,grid,gf);
  }
  if (prl>2 && need_g && gsa<10000)
  {
    #pragma acc update self(Td[0:gsa])
    printf("\n Td: \n");
    print_vec(gsa,grid,Td);
  }

  #pragma acc exit data delete(grid1[0:gsa6],grid2[0:gsa6])
  #pragma acc exit data delete(val0[0:gsa],val0p[0:gsa3],val1[0:iN][0:gsa],val2[0:iN][0:gsa])
  if (need_g)
  {
    #pragma acc exit data delete(val1p[0:iN][0:gsa3],val2p[0:iN][0:gsa3])
  }
  if (need_L)
  {
    #pragma acc exit data delete(val1L[0:iN][0:gsa],val2L[0:iN][0:gsa])
  }

  delete [] grid1;
  delete [] grid2;
  delete [] n2i;

  for (int i=0;i<iN;i++)
    delete [] val1[i];
  if (need_g)
  for (int i=0;i<iN;i++)
    delete [] val1p[i];
  if (need_L)
  for (int i=0;i<iN;i++)
    delete [] val1L[i];
  delete [] val1;
  delete [] val1p;
  delete [] val1L;

  for (int i=0;i<iN;i++)
    delete [] val2[i];
  if (need_g)
  for (int i=0;i<iN;i++)
    delete [] val2p[i];
  if (need_L)
  for (int i=0;i<iN;i++)
    delete [] val2L[i];
  delete [] val2;
  delete [] val2p;
  delete [] val2L;

  delete [] val0;
  delete [] val0p;

  return;
}

void wf_to_grid_gh_ke(int natoms, int* atno, double* coords, vector<vector<double> > basis, double* jCA, int gs, float* grid, float* wt, double* TL, int prl)
{
  if (prl>-1) printf("  compute_ke: Gaussian basis (single orbital only) \n");
  printf("\n WARNING: updated eval_gh_ke ftns to new procedure \n");

  int gsa = gs*natoms;
  int gsa6 = gsa*6;

  int N = basis.size();
  //int N2 = N*N;
  int* n2i = new int[natoms];
  int imaxN = get_imax_n2i(natoms,N,basis,n2i);

  int iN = imaxN;
  float** val1  = new float*[iN];
  float** val1L = new float*[iN];
  for (int i=0;i<iN;i++)
    val1[i]  = new float[gsa];
  for (int i=0;i<iN;i++)
    val1L[i] = new float[gsa];

  float* val0 = new float[gsa];
  float* valmo = new float[gsa];

  float* grid1 = new float[gsa6];
  float* grid2 = new float[gsa6];

  #pragma acc enter data create(grid1[0:gsa6],grid2[0:gsa6])
  #pragma acc enter data create(val0[0:gsa],valmo[0:gsa],val1[0:iN][0:gsa],val1L[0:iN][0:gsa])

  if (prl>1)
  {
    printf("\n jCA: \n");
    print_square(N,jCA);
  }

  #pragma acc parallel loop present(valmo[0:gsa])
  for (int j=0;j<gsa;j++)
    valmo[j] = 0.f;

  #pragma acc parallel loop present(TL[0:gsa])
  for (int j=0;j<gsa;j++)
    TL[j] = 0.;

  const int ig = 10; //first index to exp in Gaussian basis

  for (int m=0;m<natoms;m++)
  {
   //working on this block of the matrix
    int s1 = 0; if (m>0) s1 = n2i[m-1]; int s2 = n2i[m];

    float Z1 = (float)atno[m];
    double A1 = coords[3*m+0]; double B1 = coords[3*m+1]; double C1 = coords[3*m+2];

    copy_grid(gsa,grid1,grid);
    recenter_grid_zero(gsa,grid1,-A1,-B1,-C1);

    #pragma acc parallel loop collapse(2) present(val1[0:iN][0:gsa],val1L[0:iN][0:gsa])
    for (int i1=0;i1<s2-s1;i1++)
    for (int j=0;j<gsa;j++)
      val1[i1][j] = val1L[i1][j] = 0.f;

    for (int i1=s1;i1<s2;i1++)
    {
      int ii1 = i1-s1;

      vector<double> basis1 = basis[i1];
      int n1 = basis1[0]; int l1 = basis1[1]; int m1 = basis1[2]; int ng = basis1[3];
      int in = ig + ng; //index to find norm

      float* valm = val1[ii1];
      float* valL = val1L[ii1];
      for (int j=0;j<ng;j++)
      {
        double zeta1 = basis1[ig+j]; double norm1 = basis1[in+j];

        eval_gh(gsa,grid1,val0,l1,m1,norm1,zeta1);

       #pragma acc parallel loop present(val0[0:gsa],valm[0:gsa])
        for (int k=0;k<gsa;k++)
          valm[k] += val0[k];

        eval_gh_ke(gsa,grid1,val0,n1,l1,norm1,zeta1);

       #pragma acc parallel loop present(val0[0:gsa],valL[0:gsa])
        for (int k=0;k<gsa;k++)
          valL[k] += val0[k];
      }
    }

   //compute all
    for (int i1=s1;i1<s2;i1++)
    {
      float* valm = val1[i1-s1];
      float* valL = val1L[i1-s1];

      float c1 = jCA[i1*N+0];

     #pragma acc parallel loop present(valmo[0:gsa],valm[0:gsa])
      for (int j=0;j<gsa;j++)
        valmo[j] += c1*valm[j];

     #pragma acc parallel loop present(TL[0:gsa],valL[0:gsa])
      for (int j=0;j<gsa;j++)
        TL[j] += c1*valL[j];
    }
  }


  {
   //check total density
    float* rho = new float[gsa];
    #pragma acc enter data create(rho[0:gsa])

    #pragma acc parallel loop present(rho[0:gsa],valmo[0:gsa])
    for (int j=0;j<gsa;j++)
      rho[j] = valmo[j]*valmo[j];

    double d1 = 0.;
    #pragma acc parallel loop present(rho[0:gsa],wt[0:gsa]) reduction(+:d1)
    for (int j=0;j<gsa;j++)
      d1 += rho[j]*wt[j];

    printf("   total density (v1): %9.6f \n",d1);

    #pragma acc exit data delete(rho[0:gsa])
    delete [] rho;
  }


  float ket = 0.;
  #pragma acc parallel loop present(TL[0:gsa],valmo[0:gsa],wt[0:gsa]) reduction(+:ket)
  for (int j=0;j<gsa;j++)
    ket += valmo[j]*TL[j]*wt[j];
  printf("\n total KE: %9.6f \n",ket);


  float thresh = 1.e-12;
  #pragma acc parallel loop present(valmo[0:gsa])
  for (int j=0;j<gsa;j++)
  if (fabs(valmo[j])<thresh)
    valmo[j] = thresh;

  #pragma acc parallel loop present(TL[0:gsa],valmo[0:gsa])
  for (int j=0;j<gsa;j++)
    TL[j] *= -0.5/valmo[j];

  if (prl>-2)
  {
    #pragma acc update self(valmo[0:gsa])
    printf("\n MO: \n");
    print_vec(gsa,grid,valmo);
  }
  if (prl>2)
  {
    #pragma acc update self(TL[0:gsa])
    printf("\n ke: \n");
    print_vec(gsa,grid,TL);
  }

  #pragma acc exit data delete(grid1[0:gsa6],grid2[0:gsa6])
  #pragma acc exit data delete(val0[0:gsa],valmo[0:gsa],val1[0:iN][0:gsa],val1L[0:iN][0:gsa])

  delete [] grid1;
  delete [] grid2;
  delete [] n2i;

  delete [] val0;
  for (int i=0;i<iN;i++)
    delete [] val1[i];
  for (int i=0;i<iN;i++)
    delete [] val1L[i];
  delete [] val1;
  delete [] val1L;


  return;
}

void eval_ghd_ke(int gs, double* grid, double* val1, int n1, int l1, double norm1, const double zeta1)
{
  int gs6 = 6*gs;

  int nnm = n1*(n1-1);
  int llp = l1*(l1+1);
  int nml = nnm-llp;
  double fz2 = 4.*zeta1*zeta1;
  double ta = 2.*zeta1*(1.+2.*n1);

  #pragma acc parallel loop present(val1[0:gs],grid[0:gs6])
  for (int j=0;j<gs;j++)
  {
    double r = grid[6*j+3];
    double r2 = r*r;
    val1[j] = -ta + nml/r2 + fz2*r2;
  }

  if (norm1!=1.)
  #pragma acc parallel loop present(val1[0:gs])
  for (int j=0;j<gs;j++)
    val1[j] *= norm1;

  return;
}

void eval_gh_ke(int gs, float* grid, float* val1, int n1, int l1, float norm1, const float zeta1)
{
  int gs6 = 6*gs;

  int nnm = n1*(n1-1);
  int llp = l1*(l1+1);
  float fz2 = 4.*zeta1*zeta1;
  float ta = 2.*zeta1*(1+2*n1);
 #pragma acc parallel loop present(val1[0:gs],grid[0:gs6])
  for (int j=0;j<gs;j++)
  {
    float r = grid[6*j+3];
    float r2 = r*r;
    val1[j] = -ta + (nnm-llp)/r2 + fz2*r2;
  }

  #pragma acc parallel loop present(val1[0:gs])
  for (int j=0;j<gs;j++)
    val1[j] *= norm1;

  return;
}

int eval_gh_full(int gs, float* grid, float** val1, int i1, int natoms, int nbas, int nenv, int N, int* atm, int* bas, double* env)
{
  int shl_size = 0;
  printf("\n ERROR: eval_gh_full not available \n");
  //gen_gto_on_grid<float>(nbas,natoms,nenv,bas,atm,env,
  //    grid,gs,N,i1,val1,shl_size);

  if (shl_size<1) { printf("\n ERROR: shl_size must be >0 (eval_gh_full) \n"); exit(-1); }

  return shl_size;
}

void eval_hess_ghd(int gs, double* grid, double* val, int n1, int l1, int m1, double norm1, double zeta1)
{
  int gs6 = 6*gs;
  int nlm = n1-l1-1;
  double nlm2 = nlm*nlm;
  double nlmo2 = nlm*0.5;
  double ntm = 0.5*nlm-2.;
  double zt2 = zeta1*zeta1;

  if (l1==0)
  {
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double r2 = r*r;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double nnrr = (nlm-2.)*nlm-4.*nlm*r2*zeta1+4.*r2*r2*zt2;

      val[6*i+0] = g1*rp*(nlm2*x2+2*r4*zeta1*(-1+2*x2*zeta1)+nlm*(y2+z2+x2*(-1-4*r2*zeta1)));
      val[6*i+1] = g1*rp*nnrr*x*y;
      val[6*i+2] = g1*rp*nnrr*x*z;
      val[6*i+3] = g1*rp*(nlm2*y2+2*r4*zeta1*(-1+2*y2*zeta1)+nlm*(x2-y2+z2-4*r2*y2*zeta1));
      val[6*i+4] = g1*rp*nnrr*y*z;
      val[6*i+5] = g1*rp*(nlm2*z2+2*r4*zeta1*(-1+2*z2*zeta1)+nlm*(x2+y2-z2-4*r2*z2*zeta1));
    }
  }

  else if (l1==1)
  {
   //different labels compared to Slater basis
    if (m1==-1) //x
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double r2 = r*r;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double nnrr = (nlm-2.)*nlm-4.*nlm*r2*zeta1+4.*r2*r2*zt2;

      val[6*i+0] = g1*rp*x*(nlm2*x2+3*nlm*(y2+z2)+nlm*x2*(1-4*r2*zeta1)+2*r4*zeta1*(-3+2*x2*zeta1));
      val[6*i+1] = g1*rp*y*(nlm2*x2+2*r4*zeta1*(-1+2*x2*zeta1)+nlm*(y2+z2+x2*(-1-4*r2*zeta1)));
      val[6*i+2] = g1*rp*z*(nlm2*x2+2*r4*zeta1*(-1+2*x2*zeta1)+nlm*(y2+z2+x2*(-1-4*r2*zeta1)));
      val[6*i+3] = g1*rp*x*(nlm2*y2+2*r4*zeta1*(-1+2*y2*zeta1)+nlm*(x2-y2+z2-4*r2*y2*zeta1));
      val[6*i+4] = g1*rp*nnrr*x*y*z;
      val[6*i+5] = g1*rp*x*(nlm2*z2+2*r4*zeta1*(-1+2*z2*zeta1)+nlm*(x2+y2-z2-4*r2*z2*zeta1));
    }
    else if (m1==0) //y
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double r2 = r*r;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double nnrr = (nlm-2.)*nlm-4.*nlm*r2*zeta1+4.*r2*r2*zt2;

      val[6*i+0] = g1*rp*y*(nlm2*x2+2*r4*zeta1*(-1+2*x2*zeta1)+nlm*(y2+z2+x2*(-1-4*r2*zeta1)));
      val[6*i+1] = g1*rp*x*(nlm2*y2+2*r4*zeta1*(-1+2*y2*zeta1)+nlm*(x2-y2+z2-4*r2*y2*zeta1));
      val[6*i+2] = g1*rp*nnrr*x*y*z;
      val[6*i+3] = g1*rp*y*(nlm2*y2+2*r4*zeta1*(-3+2*y2*zeta1)+nlm*(3*x2+y2+3*z2-4*r2*y2*zeta1));
      val[6*i+4] = g1*rp*z*(nlm2*y2+2*r4*zeta1*(-1+2*y2*zeta1)+nlm*(x2-y2+z2-4*r2*y2*zeta1));
      val[6*i+5] = g1*rp*y*(nlm2*z2+2*r4*zeta1*(-1+2*z2*zeta1)+nlm*(x2+y2-z2-4*r2*z2*zeta1));
    }
    else //z
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double r2 = r*r;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double nnrr = (nlm-2.)*nlm-4.*nlm*r2*zeta1+4.*r2*r2*zt2;

      val[6*i+0] = g1*rp*z*(nlm2*x2+2*r4*zeta1*(-1+2*x2*zeta1)+nlm*(y2+z2+x2*(-1-4*r2*zeta1)));
      val[6*i+1] = g1*rp*nnrr*x*y*z;
      val[6*i+2] = g1*rp*x*(nlm2*z2+2*r4*zeta1*(-1+2*z2*zeta1)+nlm*(x2+y2-z2-4*r2*z2*zeta1));
      val[6*i+3] = g1*rp*z*(nlm2*y2+2*r4*zeta1*(-1+2*y2*zeta1)+nlm*(x2-y2+z2-4*r2*y2*zeta1));
      val[6*i+4] = g1*rp*y*(nlm2*z2+2*r4*zeta1*(-1+2*z2*zeta1)+nlm*(x2+y2-z2-4*r2*z2*zeta1));
      val[6*i+5] = g1*rp*z*(nlm2*z2+2*r4*zeta1*(-3+2*z2*zeta1)+nlm*(3*x2+3*y2+z2-4*r2*z2*zeta1));
    }
  }

  else if (l1==2)
  {
   //xy yz, z2, xz, x2-y2
    if (m1==-2) //xy
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double r2 = r*r;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double rpo = pow(r2,nlmo2);
      double nnrr = (nlm-2.)*nlm-4.*nlm*r2*zeta1+4.*r2*r2*zt2;

      val[6*i+0] = g1*rp*x*y*(nlm2*x2+3*nlm*(y2+z2)+nlm*x2*(1-4*r2*zeta1)+2*r4*zeta1*(-3+2*x2*zeta1));
      val[6*i+1] = g1*rpo*((nlm2*x2*y2)/r4+(-1+2*x2*zeta1)*(-1+2*y2*zeta1)+(nlm*(x4+y4+x2*z2+y2*z2-4*r2*x2*y2*zeta1))/r4);
      val[6*i+2] = g1*rp*y*z*(nlm2*x2+2*r4*zeta1*(-1+2*x2*zeta1)+nlm*(y2+z2+x2*(-1-4*r2*zeta1)));
      val[6*i+3] = g1*rp*x*y*(nlm2*y2+2*r4*zeta1*(-3+2*y2*zeta1)+nlm*(3*x2+y2+3*z2-4*r2*y2*zeta1));
      val[6*i+4] = g1*rp*x*z*(nlm2*y2+2*r4*zeta1*(-1+2*y2*zeta1)+nlm*(x2-y2+z2-4*r2*y2*zeta1));
      val[6*i+5] = g1*rp*x*y*(nlm2*z2+2*r4*zeta1*(-1+2*z2*zeta1)+nlm*(x2+y2-z2-4*r2*z2*zeta1));
    }
    else if (m1==-1) //yz
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double y4 = y2*y2;
      double z4 = z2*z2;
      double r2 = r*r;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double rpo = pow(r2,nlmo2);
      double nnrr = (nlm-2.)*nlm-4.*nlm*r2*zeta1+4.*r2*r2*zt2;

      val[6*i+0] = g1*rp*y*z*(nlm2*x2+2*r4*zeta1*(-1+2*x2*zeta1)+nlm*(y2+z2+x2*(-1-4*r2*zeta1)));
      val[6*i+1] = g1*rp*x*z*(nlm2*y2+2*r4*zeta1*(-1+2*y2*zeta1)+nlm*(x2-y2+z2-4*r2*y2*zeta1));
      val[6*i+2] = g1*rp*x*y*(nlm2*z2+2*r4*zeta1*(-1+2*z2*zeta1)+nlm*(x2+y2-z2-4*r2*z2*zeta1));
      val[6*i+3] = g1*rp*y*z*(nlm2*y2+2*r4*zeta1*(-3+2*y2*zeta1)+nlm*(3*x2+y2+3*z2-4*r2*y2*zeta1));
      val[6*i+4] = g1*rpo*(nlm2*y2*z2/r4+(-1+2*y2*zeta1)*(-1+2*z2*zeta1)+(nlm*(x2*y2+y4+x2*z2+z4-4*r2*y2*z2*zeta1))/r4);
      val[6*i+5] = g1*rp*y*z*(nlm2*z2+2*r4*zeta1*(-3+2*z2*zeta1)+nlm*(3*x2+3*y2+z2-4*r2*z2*zeta1));
    }
    else if (m1==0) //z2
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double z4 = z2*z2;
      double r2 = r*r;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double rpo = pow(r2,nlmo2);
      double nnrr = (nlm-2.)*nlm-4.*nlm*r2*zeta1+4.*r2*r2*zt2;
      double x2py22 = pow(x2+y2,2.);

      val[6*i+0] = g1*rpo*(-2+(nlm*(-((x2+y2)*((3+nlm)*x2+y2))+((-7+2*nlm)*x2+y2)*z2+2*z4))/r4+(2*((x2+y2)*((5+2*nlm)*x2+y2)-((-3+4*nlm)*x2+y2)*z2-2*z4)*zeta1)/r2-4*x2*(x2+y2-2*z2)*zt2);
      val[6*i+1] = g1*rp*x*y*(-nlm*(2+nlm)*(x2+y2)+2*(-4+nlm)*nlm*z2+4*r2*((2+nlm)*(x2+y2)-2*(-1+nlm)*z2)*zeta1-4*r4*(x2+y2-2*z2)*zt2);
      val[6*i+2] = g1*rp*x*z*(-((-4+nlm)*nlm*(x2+y2))+2*(-1+nlm)*nlm*z2+4*r2*((-1+nlm)*(x2+y2)-(1+2*nlm)*z2)*zeta1-4*r4*(x2+y2-2*z2)*zt2);
      val[6*i+3] = g1*rpo*(-2+(nlm*(-((x2+y2)*(x2+(3+nlm)*y2))+(x2+(-7+2*nlm)*y2)*z2+2*z4))/r4+(2*((x2+y2)*(x2+(5+2*nlm)*y2)-(x2+(-3+4*nlm)*y2)*z2-2*z4)*zeta1)/r2-4*y2*(x2+y2-2*z2)*zt2);
      val[6*i+4] = g1*rp*y*z*(-((-4+nlm)*nlm*(x2+y2))+2*(-1+nlm)*nlm*z2+4*r2*((-1+nlm)*(x2+y2)-(1+2*nlm)*z2)*zeta1-4*r4*(x2+y2-2*z2)*zt2);
      val[6*i+5] = g1*rpo*(4+(nlm*(-x2py22-(-11+nlm)*(x2+y2)*z2+2*(3+nlm)*z4))/r4+(2*(x2py22+(-9+2*nlm)*(x2+y2)*z2-2*(5+2*nlm)*z4)*zeta1)/r2-4*z2*(x2+y2-2*z2)*zt2);
    }
    else if (m1==1) //xz
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double r2 = r*r;
      double x4 = x2*x2;
      double z4 = z2*z2;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double rpo = pow(r2,nlmo2);
      double nnrr = (nlm-2.)*nlm-4.*nlm*r2*zeta1+4.*r2*r2*zt2;

      val[6*i+0] = g1*rp*x*z*(nlm2*x2+3*nlm*(y2+z2)+nlm*x2*(1-4*r2*zeta1)+2*r4*zeta1*(-3+2*x2*zeta1));
      val[6*i+1] = g1*rp*y*z*(nlm2*x2+2*r4*zeta1*(-1+2*x2*zeta1)+nlm*(y2+z2+x2*(-1-4*r2*zeta1)));
      val[6*i+2] = g1*rpo*(nlm2*x2*z2/r4+(-1+2*x2*zeta1)*(-1+2*z2*zeta1)+(nlm*(x4+x2*y2+y2*z2+z4-4*r2*x2*z2*zeta1))/r4);
      val[6*i+3] = g1*rp*x*z*(nlm2*y2+2*r4*zeta1*(-1+2*y2*zeta1)+nlm*(x2-y2+z2-4*r2*y2*zeta1));
      val[6*i+4] = g1*rp*x*y*(nlm2*z2+2*r4*zeta1*(-1+2*z2*zeta1)+nlm*(x2+y2-z2-4*r2*z2*zeta1));
      val[6*i+5] = g1*rp*x*z*(nlm2*z2+2*r4*zeta1*(-3+2*z2*zeta1)+nlm*(3*x2+3*y2+z2-4*r2*z2*zeta1));
    }
    else if (m1==2) //x2-y2
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double r2 = r*r;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double rpo = pow(r2,nlmo2);
      double nnrr = (nlm-2.)*nlm-4.*nlm*r2*zeta1+4.*r2*r2*zt2;

      val[6*i+0] = g1*rpo*(2+(nlm2*x2*(x-y)*(x+y))/r4+2*zeta1*(y2+x2*(-5+2*(x-y)*(x+y)*zeta1))+(nlm*(-y2*(y2+z2)-4*x4*x2*zeta1+x4*(3-4*z2*zeta1)+x2*(5*z2+2*y2*(3+2*(y2+z2)*zeta1))))/r4);
      val[6*i+1] = g1*rp*x*(x-y)*y*(x+y)*((-2+nlm)*nlm-4*nlm*r2*zeta1+4*r4*zt2);
      val[6*i+2] = g1*rp*x*z*(nlm2*(x-y)*(x+y)+4*r4*zeta1*(-1+(x-y)*(x+y)*zeta1)+2*nlm*(2*y2+z2+2*r2*(-x+y)*(x+y)*zeta1));
      val[6*i+3] = g1*rpo*(-2+(nlm2*(x-y)*y2*(x+y))/r4+(nlm*(x4-6*x2*y2-3*y4+x2*z2-5*y2*z2-4*r2*(x-y)*y2*(x+y)*zeta1))/r4+2*zeta1*(5*y2-2*y4*zeta1+x2*(-1+2*y2*zeta1)));
      val[6*i+4] = -g1*rp*y*z*(nlm2*(-x2+y2)-4*r4*zeta1*(1+(x-y)*(x+y)*zeta1)+2*nlm*(2*x2+z2+2*r2*(x-y)*(x+y)*zeta1));
      val[6*i+5] = g1*rpo*(x-y)*(x+y)*((nlm*(x2+y2+(-1+nlm)*z2))/r4-2*zeta1-(4*nlm*z2*zeta1)/r2+4*z2*zt2);
    }
  } //d ftns

  else if (l1==3)
  {
   //y(3x2-y2), xyz, y(5z2-r2), 5z3-3zr2, x(5z2-r2), (x2-y2)z, x(x2-3y2)
    if (m1==-3) //y(3x2-y2)
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;
      double r2 = r*r;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double rpo = pow(r2,nlmo2);

      val[6*i+0] = g1*rpo*y*(6+(nlm2*(3*x4-x2*y2))/r4+(nlm*(9*x4+16*x2*y2-y4+15*x2*z2-y2*z2-4*r2*x2*(3*x2-y2)*zeta1))/r4+2*zeta1*(y2+6*x4*zeta1-x2*(15+2*y2*zeta1)));
      val[6*i+1] = g1*rpo*x*(6+(nlm2*(3*x2*y2-y4))/r4+6*x2*zeta1*(-1+2*y2*zeta1)-2*y2*zeta1*(3+2*y2*zeta1)+(nlm*(5*y4+3*(x4+(x2+y2)*z2)+4*r2*y2*(-3*x2+y2)*zeta1))/r4);
      val[6*i+2] = g1*2*rpo*x*y*z*((nlmo2*(3*nlm*x2+8*y2-nlm*y2+6*z2))/r4-6*zeta1+(2*nlm*(-3*x2+y2)*zeta1)/r2+2*(3*x2-y2)*zt2);
      val[6*i+3] = g1*rpo*y*(-6+(nlm2*(3*x2*y2-y4))/r4+(nlm*(9*x4-4*x2*y2-5*y4+9*x2*z2-7*y2*z2+4*r2*y2*(-3*x2+y2)*zeta1))/r4+2*zeta1*(7*y2-2*y4*zeta1+x2*(-9+6*y2*zeta1)));
      val[6*i+4] = g1*rp*z*(nlm2*(3*x2*y2-y4)+nlm*(3*x4-6*x2*y2-y4+3*x2*z2-3*y2*z2+4*r2*y2*(-3*x2+y2)*zeta1)+2*r4*zeta1*(3*y2-2*y4*zeta1+x2*(-3+6*y2*zeta1)));
      val[6*i+5] = g1*rpo*y*(3*x2-y2)*((nlm*(x2+y2+(-1+nlm)*z2))/r4-2*zeta1-(4*nlm*z2*zeta1)/r2+4*z2*zt2);
   }
    else if (m1==-2) //xyz
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;
      double r2 = r*r;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double rpo = pow(r2,nlmo2);

      val[6*i+0] = g1*rp*x*y*z*(nlm2*x2+3*nlm*(y2+z2)+nlm*x2*(1-4*r2*zeta1)+2*r4*zeta1*(-3+2*x2*zeta1));
      val[6*i+1] = g1*rpo*z*((nlm2*x2*y2)/r4+(-1+2*x2*zeta1)*(-1+2*y2*zeta1)+(nlm*(x4+y4+x2*z2+y2*z2-4*r2*x2*y2*zeta1))/r4);
      val[6*i+2] = g1*rpo*y*((nlm2*x2*z2)/r4+(-1+2*x2*zeta1)*(-1+2*z2*zeta1)+(nlm*(x4+x2*y2+y2*z2+z4-4*r2*x2*z2*zeta1))/r4);
      val[6*i+3] = g1*rp*x*y*z*(nlm2*y2+2*r4*zeta1*(-3+2*y2*zeta1)+nlm*(3*x2+y2+3*z2-4*r2*y2*zeta1));
      val[6*i+4] = g1*rpo*x*((nlm2*y2*z2)/r4+(-1+2*y2*zeta1)*(-1+2*z2*zeta1)+(nlm*(x2*y2+y4+x2*z2+z4-4*r2*y2*z2*zeta1))/r4);
      val[6*i+5] = g1*rp*x*y*z*(nlm2*z2+2*r4*zeta1*(-3+2*z2*zeta1)+nlm*(3*x2+3*y2+z2-4*r2*z2*zeta1));
    }
    else if (m1==-1) //y(5z2-r2)
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;
      double x2y22 = pow(x2+y2,2.);
      double r2 = r*r;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double rpo = pow(r2,nlmo2);

      val[6*i+0] = g1*rpo*y*(-2+(-nlm2*x2*(x2+y2-4*z2)-nlm*(3*x4+(y-2*z)*(y+2*z)*(y2+z2)+x2*(4*y2+9*z2))+4*nlm*r2*x2*(x2+y2-4*z2)*zeta1+2*r4*zeta1*(y2-4*z2+x2*(5-2*(x2+y2-4*z2)*zeta1)))/r4);
      val[6*i+1] = g1*rpo*x*(-2+(-nlm2*y2*(x2+y2-4*z2)-nlm*(x4+3*y4+9*y2*z2-4*z4+x2*(4*y2-3*z2))+4*nlm*r2*y2*(x2+y2-4*z2)*zeta1+2*r4*zeta1*(x2+5*y2-4*z2-2*y2*(x2+y2-4*z2)*zeta1))/r4);
      val[6*i+2] = g1*2*rpo*x*y*z*((3*nlm)/r2-((-2+nlm)*nlm*(x2+y2-4*z2))/(2*r4)-6*zeta1+(2*nlm*(x2+y2-4*z2)*zeta1)/r2-2*(x2+y2-4*z2)*zt2);
      val[6*i+3] = g1*rpo*y*(-6-(4*nlm*y2)/r2-(3*nlm*(x2+y2-4*z2))/r2-((-2+nlm)*nlm*y2*(x2+y2-4*z2))/r4+8*y2*zeta1+6*(x2+y2-4*z2)*zeta1+(4*nlm*y2*(x2+y2-4*z2)*zeta1)/r2-4*y2*(x2+y2-4*z2)*zt2);
      val[6*i+4] = g1*rpo*z*(8-(nlm2*y2*(x2+y2-4*z2))/r4+2*zeta1*(x2-5*y2-4*z2-2*y2*(x2+y2-4*z2)*zeta1)+(nlm*(-x4+6*x2*y2+7*y4+3*x2*z2+y2*z2+4*z4+4*r2*y2*(x2+y2-4*z2)*zeta1))/r4);
      val[6*i+5] = g1*rpo*y*(8+(nlm*(-x2y22-(-21+nlm)*(x2+y2)*z2+4*(3+nlm)*z4))/r4+(2*(x2y22+(-19+2*nlm)*(x2+y2)*z2-4*(5+2*nlm)*z4)*zeta1)/r2-4*z2*(x2+y2-4*z2)*zt2);
    }
    else if (m1==0) //5z3-3zr2
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double r2 = r*r;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);

     //f = P*R, P = z(2z2-3x2-3y2), R = r^nlm exp(-zeta r2)
     // d_a d_b f = R/r4 * [ r4 P_ab + r2 v0 (P_a x_b + P_b x_a + delta_ab P) + x_a x_b P v2 ]
      double v0 = nlm-2.*zeta1*r2;
      double v2 = v0*v0-2.*nlm;
      double p0 = z*(2.*z2-3.*x2-3.*y2);
      double px = -6.*x*z;
      double py = -6.*y*z;
      double pz = 6.*z2-3.*x2-3.*y2;

      val[6*i+0] = g1*rp*( -6.*z*r4 + r2*v0*(2.*px*x+p0) + x2*p0*v2);
      val[6*i+1] = g1*rp*(            r2*v0*(px*y+py*x)  + x*y*p0*v2);
      val[6*i+2] = g1*rp*( -6.*x*r4 + r2*v0*(px*z+pz*x)  + x*z*p0*v2);
      val[6*i+3] = g1*rp*( -6.*z*r4 + r2*v0*(2.*py*y+p0) + y2*p0*v2);
      val[6*i+4] = g1*rp*( -6.*y*r4 + r2*v0*(py*z+pz*y)  + y*z*p0*v2);
      val[6*i+5] = g1*rp*( 12.*z*r4 + r2*v0*(2.*pz*z+p0) + z2*p0*v2);
    }
    else if (m1==1) //x(5z2-r2)
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;
      double x2y22 = pow(x2+y2,2.);
      double r2 = r*r;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double rpo = pow(r2,nlmo2);

      val[6*i+0] = g1*rpo*x*(-6-(nlm2*x2*(x2+y2-4*z2))/r4+6*(y2-4*z2)*zeta1+2*x2*zeta1*(7-2*(x2+y2-4*z2)*zeta1)+(nlm*(-5*x4-8*x2*y2-3*y4-3*x2*z2+9*y2*z2+12*z4+4*r2*x2*(x2+y2-4*z2)*zeta1))/r4);
      val[6*i+1] = g1*rpo*y*(-2+(-nlm2*x2*(x2+y2-4*z2)-nlm*(3*x4+(y-2*z)*(y+2*z)*(y2+z2)+x2*(4*y2+9*z2))+4*nlm*r2*x2*(x2+y2-4*z2)*zeta1+2*r4*zeta1*(y2-4*z2+x2*(5-2*(x2+y2-4*z2)*zeta1)))/r4);
      val[6*i+2] = g1*rpo*z*(8-(nlm2*x2*(x2+y2-4*z2))/r4+(nlm*(7*x4+6*x2*y2-y4+x2*z2+3*y2*z2+4*z4+4*r2*x2*(x2+y2-4*z2)*zeta1))/r4+2*zeta1*(y2-4*z2-x2*(5+2*(x2+y2-4*z2)*zeta1)));
      val[6*i+3] = g1*rpo*x*(-2+(-nlm2*y2*(x2+y2-4*z2)-nlm*(x4+3*y4+9*y2*z2-4*z4+x2*(4*y2-3*z2))+4*nlm*r2*y2*(x2+y2-4*z2)*zeta1+2*r4*zeta1*(x2+5*y2-4*z2-2*y2*(x2+y2-4*z2)*zeta1))/r4);
      val[6*i+4] = g1*2*rpo*x*y*z*((3*nlm)/r2-((-2+nlm)*nlm*(x2+y2-4*z2))/(2*r4)-6*zeta1+(2*nlm*(x2+y2-4*z2)*zeta1)/r2-2*(x2+y2-4*z2)*zt2);
      val[6*i+5] = g1*rpo*x*(8+(nlm*(-x2y22-(-21+nlm)*(x2+y2)*z2+4*(3+nlm)*z4))/r4+(2*(x2y22+(-19+2*nlm)*(x2+y2)*z2-4*(5+2*nlm)*z4)*zeta1)/r2-4*z2*(x2+y2-4*z2)*zt2);
    }
    else if (m1==2) //(x2-y2)z
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;
      double r2 = r*r;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double rpo = pow(r2,nlmo2);

      val[6*i+0] = g1*rpo*z*(2+(nlm2*x2*(x-y)*(x+y))/r4+2*zeta1*(y2+x2*(-5+2*(x-y)*(x+y)*zeta1))+(nlm*(-y2*(y2+z2)-4*x4*x2*zeta1+x4*(3-4*z2*zeta1)+x2*(5*z2+2*y2*(3+2*(y2+z2)*zeta1))))/r4);
      val[6*i+1] = g1*rp*x*(x-y)*y*(x+y)*z*((-2+nlm)*nlm-4*nlm*r2*zeta1+4*r4*zt2);
      val[6*i+2] = g1*rp*x*(nlm2*(x-y)*(x+y)*z2+2*r4*(1-x2*zeta1+y2*zeta1)*(1-2*z2*zeta1)+nlm*(x4-y4+x2*z2+3*y2*z2+2*z4-4*r2*(x-y)*(x+y)*z2*zeta1));
      val[6*i+3] = g1*rpo*z*(-2+(nlm2*(x-y)*y2*(x+y))/r4+(nlm*(x4-6*x2*y2-3*y4+x2*z2-5*y2*z2-4*r2*(x-y)*y2*(x+y)*zeta1))/r4+2*zeta1*(5*y2-2*y4*zeta1+x2*(-1+2*y2*zeta1)));
      val[6*i+4] = g1*rpo*y*((nlm2*(x-y)*(x+y)*z2)/r4+2*(1+(x-y)*(x+y)*zeta1)*(-1+2*z2*zeta1)+(nlm*(x4-y4-3*x2*z2-y2*z2-2*z4-4*r2*(x-y)*(x+y)*z2*zeta1))/r4);
      val[6*i+5] = g1*rp*(x-y)*(x+y)*z*(nlm2*z2+2*r4*zeta1*(-3+2*z2*zeta1)+nlm*(3*x2+3*y2+z2-4*r2*z2*zeta1));
   }
    else if (m1==3) //x(x2-3y2)
    #pragma acc parallel loop present(grid[0:gs6],val[0:gs6])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;
      double r2 = r*r;
      double r4 = r2*r2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double rpo = pow(r2,nlmo2);

      val[6*i+0] = g1*rpo*x*(6+(nlm2*(x4-3*x2*y2))/r4+(nlm*(5*x4+4*x2*y2-9*y4+7*x2*z2-9*y2*z2-4*r2*x2*(x2-3*y2)*zeta1))/r4+2*zeta1*(9*y2+2*x4*zeta1-x2*(7+6*y2*zeta1)));
      val[6*i+1] = g1*rpo*y*(-6+(nlm2*(x4-3*x2*y2))/r4+6*(x2+y2)*zeta1+4*x2*(x2-3*y2)*zt2+(nlm*(-5*x4-3*y4-3*(x2+y2)*z2-4*r2*x2*(x2-3*y2)*zeta1))/r4);
      val[6*i+2] = g1*rp*z*(nlm2*(x4-3*x2*y2)+nlm*(x4+6*x2*y2-3*y4+3*x2*z2-3*y2*z2-4*r2*x2*(x2-3*y2)*zeta1)+2*r4*zeta1*(3*y2+2*x4*zeta1-3*x2*(1+2*y2*zeta1)));
      val[6*i+3] = g1*rpo*x*(-6+(nlm2*y2*(x2-3*y2))/r4+6*y2*zeta1*(5-2*y2*zeta1)+2*x2*zeta1*(-1+2*y2*zeta1)+(nlm*(x4-16*x2*y2-9*y4+x2*z2-15*y2*z2-4*r2*y2*(x2-3*y2)*zeta1))/r4);
      val[6*i+4] = g1*2*rpo*x*y*z*((nlmo2*((-8+nlm)*x2-3*nlm*y2-6*z2))/r4+6*zeta1-(2*nlm*(x2-3*y2)*zeta1)/r2+2*(x2-3*y2)*zt2);
      val[6*i+5] = g1*rpo*x*(x2-3*y2)*((nlm*(x2+y2+(-1+nlm)*z2))/r4-2*zeta1-(4*nlm*z2*zeta1)/r2+4*z2*zt2);
    }
  }
 /*
  else if (l1==4)
  {
   //x*y * (x*x - y*y), y*z * (3.*x*x - y*y), x*y * (6.*z*z - x*x - y*y), y*z * (4.*z*z - 3.*x*x - 3.*y*y), (35.*z2*z2 - 30.*z2*r2 + 3.*r2*r2), x*z * (4.*z*z - 3.*x*x - 3.*y*y), (x2 - y2) * (6.*z*z - x2 - y2), x*z * (x*x - 3.*y*y), (x*x * (x*x - 3.*y*y) - y*y * (3.*x*x - y*y))
   //need these elements?
  }
 */
  else
  {
    printf(" ERROR: l>3 not available in eval_hess_ghd \n");
  }

  #pragma acc parallel loop present(val[0:gs6])
  for (int i=0;i<gs6;i++)
    val[i] *= norm1;

  return;
}

void eval_pd_gh(int gs, double* grid, double* val, int n1, int l1, int m1, double norm1, double zeta1)
{
  int gs3 = 3*gs;
  int nlm = n1-l1-1;
  double ntm = 0.5*nlm-1.;
  double tz = 2.*zeta1;
  double hz = 3.*zeta1;
  double fz = 4.*zeta1;
  double iz = 5.*zeta1;
  double sz = 6.*zeta1;
  double ez = 8.*zeta1;

  if (l1==0)
  {
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double v1 = nlm-2.*zeta1*r2;

      val[3*i+0] = g1*rp*v1*x;
      val[3*i+1] = g1*rp*v1*y;
      val[3*i+2] = g1*rp*v1*z;
    }
  }
  else if (l1==1)
  {
   //this label differs from the Slater basis,
   // though the ordering is the same
    if (m1==-1) //x
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double v0 = nlm-2.*zeta1*r2;
      double v1 = 1.+v0;

      val[3*i+0] = g1*rp*(y2+z2+x2*v1);
      val[3*i+1] = g1*rp*v0*x*y;
      val[3*i+2] = g1*rp*v0*x*z;
    }
    else if (m1==0) //y
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double v0 = nlm-2.*zeta1*r2;
      double v1 = 1.+v0;

      val[3*i+0] = g1*rp*v0*x*y;
      val[3*i+1] = g1*rp*(x2+z2+y2*v1);
      val[3*i+2] = g1*rp*v0*y*z;
    }
    else //z
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double v0 = nlm-2.*zeta1*r2;
      double v1 = 1.+v0;

      val[3*i+0] = g1*rp*v0*x*z;
      val[3*i+1] = g1*rp*v0*y*z;
      val[3*i+2] = g1*rp*(x2+y2+z2*v1);
    }
  }
  else if (l1==2)
  {
    if (m1==-2) //xy
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double v0 = nlm-2.*zeta1*r2;
      double v1 = 1.+v0;

      val[3*i+0] = g1*rp*(y2+z2+x2*v1)*y;
      val[3*i+1] = g1*rp*(x2+z2+y2*v1)*x;
      val[3*i+2] = g1*rp*v0*x*y*z;
    }
    else if (m1==-1) //yz
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double v0 = nlm-2.*zeta1*r2;
      double v1 = 1.+v0;

      val[3*i+0] = g1*rp*v0*x*y*z;
      val[3*i+1] = g1*rp*(x2+z2+y2*v1)*z;
      val[3*i+2] = g1*rp*(x2+y2+z2*v1)*y;
    }
    else if (m1==0) //z2
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double z4 = z2*z2;
      double x2y2 = x2+y2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double v1 = -2.-nlm+2.*zeta1*x2y2;
      double v2 = 1.-nlm+zeta1*x2y2;
      double v3 = 4.-nlm+2.*zeta1*x2y2;
      double v4 = 2.+nlm-zeta1*x2y2;

      val[3*i+0] = g1*rp*(x2y2*v1 - 2.*v2*z2 - fz*z4)*x;
      val[3*i+1] = g1*rp*(x2y2*v1 - 2.*v2*z2 - fz*z4)*y;
      val[3*i+2] = g1*rp*(x2y2*v3+2.*v4*z2 - fz*z4)*z;
    }
    else if (m1==1) //xz
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double v0 = nlm-2.*zeta1*r2;
      double v1 = 1.+v0;

      val[3*i+0] = g1*rp*(y2+z2+x2*v1)*z;
      val[3*i+1] = g1*rp*v0*x*y*z;
      val[3*i+2] = g1*rp*(x2+y2+z2*v1)*x;
    }
    else if (m1==2) //x2-y2
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double y2z2 = y2+z2;
      double v0 = 2.+nlm-tz*z2;
      double v1 = 2.-nlm+tz*y2z2;

      val[3*i+0] = g1*rp*(-tz*x2*x2 + 2.*z2 + x2*v0 + y2*v1)*x;
      val[3*i+1] = g1*rp*(-tz*x2*x2 - 2.*z2 + x2*(v0-4.) + y2*(v1-4.))*y;
      val[3*i+2] = g1*rp*(nlm-tz*r2)*(x-y)*(x+y)*z;
    }
  }
  else if (l1==3)
  {
    if (m1==-3) //(3x2-y2)y
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);

      val[3*i+0] = g1*rp*x*y*(-sz*x4 + 6.*z2 + x2*(6. + 3.*nlm - fz*y2 - sz*z2) +  y2*(6. - nlm + tz*(y2 + z2)));
      val[3*i+1] = g1*rp*(tz*y2*y4 + x4*(3. - sz*y2) - 3.*y2*z2 - y4*(3. + nlm - tz*z2) + x2*(3.*z2 + y2*(3.*nlm - fz*y2 - sz*z2)));
      val[3*i+2] = g1*rp*y*(-3.*x2 + y2)*z*(-nlm + tz*r2);
      //val[3*i+0] = g1*rp*(-sz*x4 + 6.*z2 + x2*(6. + 3.*nlm - fz*y2 - sz*z2) + y2*(6. - nlm + tz*(y2+z2)))*x*y;
      //val[3*i+1] = g1*rp*(tz*y2*y4 + x4*(3. - sz*y2) - 3.*y2*z2 - y4*(3. + nlm - tz*z2) + x2*(3.*z2 + y2*(3.*nlm - fz*y2 - sz*z2)));
      //val[3*i+2] = g1*rp*y*(-3.*x2 + y2)*z*(-nlm + tz*r2)*y*z;
    }
    else if (m1==-2) //xyz
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double x2y2 = x2+y2;
      double y2z2 = y2+z2;

      val[3*i+0] = g1*rp*(y2 + z2 + x2*(1. + nlm - tz*r2))*y*z;
      val[3*i+1] = g1*rp*(x2*(1. - tz*y2) + z2 + y2*(1. + nlm - tz*y2z2))*x*z;
      val[3*i+2] = g1*rp*(x2 + y2 + (1. + nlm - tz*x2y2)*z2 - tz*z4)*x*y;
    }
    else if (m1==-1) //(4z2-x2-y2)y
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double x2y2 = x2+y2;

      val[3*i+0] = g1*rp*(x2y2*(-2. - nlm + tz*x2y2) - 2.*(1. - 2.*nlm + hz*x2y2)*z2 - ez*z4)*x*y;
      val[3*i+1] = g1*rp*(x2y2*(-x2 - (3. + nlm - tz*x2)*y2 + tz*y4) + (3.*x2 + (1. + 4.*nlm - sz*x2)*y2 - sz*y4)*z2 +  4.*(1. - tz*y2)*z4);
      val[3*i+2] = g1*rp*(x2y2*(8. - nlm + tz*x2y2) + 2.*(4. + 2.*nlm - hz*x2y2)*z2 - ez*z4)*y*z;
    }
    else if (m1==0) //(2z2-3x2-3y2)z
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double x2y2 = x2+y2;

      val[3*i+0] = g1*rp*(3.*x2y2*(-2. - nlm + tz*x2y2) + 2.*(-3. + nlm + zeta1*x2y2)*z2 - fz*z4)*x*z;
      val[3*i+1] = g1*rp*(3.*x2y2*(-2. - nlm + tz*x2y2) + 2.*(-3. + nlm + zeta1*x2y2)*z2 - fz*z4)*y*z;
      val[3*i+2] = g1*rp*(-3.*x2y2*x2y2 + 3.*x2y2*(1. - nlm + tz*x2y2)*z2 + 2.*(3. + nlm + zeta1*x2y2)*z4 - fz*z4*z2);
    }
    else if (m1==1) //(4z2-x2-y2)x
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double x2y2 = x2+y2;

      val[3*i+0] = g1*rp*(x2y2*(-y2 + x2*(-3. - nlm + tz*x2y2)) + (3.*y2 + x2*(1. + 4.*nlm - sz*x2y2))*z2 + 4.*(1. - tz*x2)*z4);
      val[3*i+1] = g1*rp*(x2y2*(-2. - nlm + tz*x2y2) - 2.*(1. - 2.*nlm + hz*x2y2)*z2 - ez*z4)*x*y;
      val[3*i+2] = g1*rp*(x2y2*(8. - nlm + tz*x2y2) + 2.*(4. + 2.*nlm - hz*x2y2)*z2 - ez*z4)*x*z;
    }
    else if (m1==2) //(x2-y2)z
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double x2y2 = x2+y2;
      double y2z2 = y2+z2;

      val[3*i+0] = g1*rp*(-tz*x4 + 2.*z2 + x2*(2. + nlm - tz*z2) +  y2*(2. - nlm + tz*y2z2))*x*z;
      val[3*i+1] = g1*rp*(-tz*x4 - 2.*z2 + x2*(-2. + nlm - tz*z2) +  y2*(-2. - nlm + tz*y2z2))*y*z;
      val[3*i+2] = g1*rp*(x-y)*(x+y)*(x2 + y2 + (1. + nlm - tz*x2y2)*z2 - tz*z4); //sign fixed
    }
    else if (m1==3) //(x2-3y2)x
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);
      double y2z2 = y2+z2;

      val[3*i+0] = g1*rp*(-tz*x4*x2 - 3.*y2*y2z2 + x4*(3. + nlm + fz*y2 - tz*z2) + 3.*x2*(z2 + y2*(-nlm + tz*y2z2)));
      val[3*i+1] = g1*rp*(-tz*x4 + sz*y4 - 6.*z2 - 3.*y2*(2. + nlm - tz*z2) + x2*(-6. + nlm + fz*y2 - tz*z2))*x*y;
      val[3*i+2] = g1*rp*x*(x2 - 3.*y2)*z*(nlm - tz*r2);
    }
  }
  else if (l1==4)
  {
    if (m1==-4) //x*y * (x*x - y*y)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);

      val[3*i+0] = g1*rp*y*(-tz*x4*x2 - y2*(y2 + z2) + x4*(3. + nlm - tz*z2) +  x2*(3.*z2 + y2*(2. - nlm + tz*(y2 + z2))));
      val[3*i+1] = g1*rp*x*(tz*y4*y2 + x4*(1. - tz*y2) - 3.*y2*z2 - y4*(3. + nlm - tz*z2) + x2*(z2 + y2*(-2. + nlm - tz*z2)));
      val[3*i+2] = g1*rp*x*(x-y)*y*(x+y)*z*(nlm - tz*r2);
    }
    else if (m1==-3) //y*z * (3.*x*x - y*y)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);

      val[3*i+0] = g1*rp*x*y*z*(-sz*x4 + tz*y4 + 6.*z2 + x2*(6. + 3.*nlm - fz*y2 - sz*z2) + y2*(6. - nlm + tz*z2));
      val[3*i+1] = g1*rp*z*(tz*y4*y2 + x4*(3. - sz*y2) - 3.*y2*z2 +  y4*(-3. - nlm + tz*z2) +  x2*(3.*z2 + y2*(3.*nlm - fz*y2 - sz*z2)));
      val[3*i+2] = g1*rp*y*(x4*(3. - sz*z2) + x2*(2.*y2 + (3. + 3.*nlm - fz*y2)*z2 - sz*z4) + y2*(-y2 + (-1. - nlm + tz*y2)*z2 + tz*z4));
    }
    else if (m1==-2) //x*y * (6.*z*z - x*x - y*y)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);

      val[3*i+0] = g1*rp*2.*y*(zeta1*x4*x2 - 0.5*y4 + 2.5*y2*z2 + 3.*z4 + x4*(-1.5 - 0.5*nlm + tz*y2 - iz*z2) + x2*(zeta1*y4 + z2*(1.5 + 3.*nlm - sz*z2) +  y2*(-2. - 0.5*nlm - iz*z2)));
      val[3*i+1] = g1*rp*2.*x*(zeta1*y4*y2 + x4*(-0.5 + zeta1*y2) + 3.*z4 + y2*z2*(1.5 + 3.*nlm - sz*z2) + y4*(-1.5 - 0.5*nlm - iz*z2) +  x2*(tz*y4 + 2.5*z2 + y2*(-2. - 0.5*nlm - iz*z2)));
      val[3*i+2] = g1*rp*2.*x*y*z*(zeta1*x4 + zeta1*y4 + z2*(6. + 3.*nlm - sz*z2) +  y2*(6. - 0.5*nlm - iz*z2) + x2*(6. - 0.5*nlm + tz*y2 - iz*z2));
    }
    else if (m1==-1) //y*z * (4.*z*z - 3.*x*x - 3.*y*y)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);

      val[3*i+0] = g1*rp*x*y*z*(sz*x4 + sz*y4 + z2*(-6. + 4.*nlm - ez*z2) + y2*(-6. - 3.*nlm - tz*z2) + x2*(-6. - 3.*nlm + 12.*zeta1*y2 - tz*z2));
      val[3*i+1] = g1*rp*z*(sz*y4*y2 + x4*(-3. + sz*y2) + 4.*z4 + y2*z2*(-5. + 4.*nlm - ez*z2) + y4*(-9. - 3.*nlm - tz*z2) + x2*(12.*zeta1*y4 + 1.*z2 + y2*(-12. - 3.*nlm - tz*z2)));
      val[3*i+2] = g1*rp*y*(-3.*y4 + y2*(9. - 3.*nlm + sz*y2)*z2 + (12. + 4.*nlm - tz*y2)*z4 - ez*z4*z2 + x4*(-3. + sz*z2) + x2*(-6.*y2 + (9. - 3.*nlm + 12.*zeta1*y2)*z2 - tz*z4));
    }
    else if (m1==0) //(35.*z2*z2 - 30.*z2*r2 + 3.*r2*r2)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);

      val[3*i+0] = g1*rp*x*(-sz*x4*x2 - sz*y4*y2 + z4*(-48. + 8.*nlm - 16.*zeta1*z2) + y2*z2*(-36. - 24.*nlm + 32.*zeta1*z2) + y4*(12. + 3.*nlm + 42.*zeta1*z2) + x4*(12. + 3.*nlm - 18.*zeta1*y2 + 42.*zeta1*z2) + x2*(-18.*zeta1*y4 + z2*(-36. - 24.*nlm + 32.*zeta1*z2) +  y2*(24. + 6.*nlm + 84.*zeta1*z2)));
      val[3*i+1] = g1*rp*y*(-sz*x4*x2 - sz*y4*y2 + z4*(-48. + 8.*nlm - 16.*zeta1*z2) + y2*z2*(-36. - 24.*nlm + 32.*zeta1*z2) + y4*(12. + 3.*nlm + 42.*zeta1*z2) + x4*(12. + 3.*nlm - 18.*zeta1*y2 + 42.*zeta1*z2) + x2*(-18.*zeta1*y4 + z2*(-36. - 24.*nlm + 32.*zeta1*z2) + y2*(24. + 6.*nlm + 84.*zeta1*z2)));
      val[3*i+2] = g1*rp*z*(-sz*x4*x2 - sz*y4*y2 + z4*(32. + 8.*nlm - 16.*zeta1*z2) + y2*z2*(-16. - 24.*nlm + 32.*zeta1*z2) + y4*(-48. + 3.*nlm + 42.*zeta1*z2) + x4*(-48. + 3.*nlm - 18.*zeta1*y2 + 42.*zeta1*z2) +  x2*(-18.*zeta1*y4 + z2*(-16. - 24.*nlm + 32.*zeta1*z2) +  y2*(-96. + 6.*nlm + 84.*zeta1*z2)));
    }
    else if (m1==1) //x*z * (4.*z*z - 3.*x*x - 3.*y*y)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);

      val[3*i+0] = g1*rp*z*(sz*x4*x2 - 3.*y4 + y2*z2 + 4.*z4 + x4*(-9. - 3.*nlm + 12.*zeta1*y2 - tz*z2) + x2*(sz*y4 + z2*(-5. + 4.*nlm - ez*z2) + y2*(-12. - 3.*nlm - tz*z2)));
      val[3*i+1] = g1*rp*x*y*z*(sz*x4 + sz*y4 + z2*(-6. + 4.*nlm - ez*z2) + y2*(-6. - 3.*nlm - tz*z2) + x2*(-6. - 3.*nlm + 12.*zeta1*y2 - tz*z2));
      val[3*i+2] = g1*rp*x*(-3.*y4 + y2*(9. - 3.*nlm + sz*y2)*z2 + (12. + 4.*nlm - tz*y2)*z4 - ez*z4*z2 + x4*(-3. + sz*z2) + x2*(-6.*y2 + (9. - 3.*nlm + 12.*zeta1*y2)*z2 - tz*z4));
      //val[3*i+0] = g1*rp*z*(sz*x4*x2 - 3.*y4 + y2*z2 + 4.*z4 + x4*(-9. - 3.*nlm + 12.*zeta1*y2 - tz*z2) + x2*(sz*y4 + z2*(-5. + 4.*nlm - ez*z2) + y2*(-12. - 3.*nlm - tz*z2)));
      //val[3*i+1] = g1*rp*x*y*z*(sz*x4 + sz*y4 + z2*(-6. + 4.*nlm - ez*z2) + y2*(-6. - 3.*nlm - tz*z2) + x2*(-6. - 3.*nlm + 12.*zeta1*y2 - tz*z2));
      //val[3*i+2] = g1*rp*x*(-3.*y4 + y2*(9. - 3.*nlm + sz*y2)*z2 + (12. + 4.*nlm - tz*y2)*z4 - ez*z4*z2 + x4*(-3. + sz*z2) + x2*(-6.*y2 + (9. - 3.*nlm + 12.*zeta1*y2)*z2 - tz*z4));
    }
    else if (m1==2) //(x2 - y2) * (6.*z*z - x2 - y2)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);

      val[3*i+0] = g1*rp*2.*x*(zeta1*x4*x2 + 0.5*nlm*y4 - zeta1*y4*y2 + y2*(6. - 3.*nlm + iz*y2)*z2 + (6. + sz*y2)*z4 + x4*(-2. - 0.5*nlm + zeta1*y2 - iz*z2)+ x2*(-2.*y2 - zeta1*y4 + z2*(4. + 3.*nlm - sz*z2)));
      val[3*i+1] = g1*rp*2.*y*(2.*x2*y2 + 2.*y4 - 6.*x2*z2 - 4.*y2*z2 - 6.*z4 + nlm*(-0.5*x4 + 0.5*y4 + 3.*x2*z2 - 3.*y2*z2) + zeta1*(x4*x2 - y4*y2 + 5.*y4*z2 + 6.*y2*z4 + x4*(y2 - 5.*z2) + x2*(-1.*y4 - 6.*z4)));
      val[3*i+2] = g1*rp*2.*z*(zeta1*x4*x2 - zeta1*y4*y2 + x4*(6. - 0.5*nlm + zeta1*y2 - iz*z2) + y4*(-6. + 0.5*nlm + iz*z2) + y2*z2*(-6. - 3.*nlm + sz*z2) + x2*((6. + 3.*nlm)*z2 + zeta1*(-y4 - 6.*z4)));
    }
    else if (m1==3) //x*z * (x*x - 3.*y*y)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);

      val[3*i+0] = -g1*rp*2.*z*(zeta1*x4*x2 + 1.5*y4 + 1.5*y2*z2 + x4*(-1.5 - 0.5*nlm - tz*y2 + zeta1*z2) + x2*(-1.5*z2 + y2*(1.5*nlm - hz*y2 - hz*z2)));
      val[3*i+1] = -g1*rp*2.*x*y*z*(zeta1*x4 - hz*y4 + 3.*z2 + y2*(3. + 1.5*nlm - hz*z2) + x2*(3. - 0.5*nlm - tz*y2 + zeta1*z2));
      val[3*i+2] = -g1*rp*2.*x*(x4*(-0.5 + zeta1*z2) + y2*(1.5*y2 + (1.5 + 1.5*nlm - hz*y2)*z2 - hz*z4) + x2*(y2 + (-0.5 - 0.5*nlm - tz*y2)*z2 + zeta1*z4));
    }
    else if (m1==4) //(x*x * (x*x - 3.*y*y) - y*y * (3.*x*x - y*y))
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double g1 = exp(-zeta1*r2);
      double rp = pow(r2,ntm);

      val[3*i+0] = -g1*rp*2.*x*(zeta1*x4*x2 + zeta1*y4*y2 + 6.*y2*z2 + y4*(6. - 0.5*nlm + zeta1*z2) + x4*(-2. - 0.5*nlm - iz*y2 + zeta1*z2) + x2*(-iz*y4 - 2.*z2 + y2*(4. + 3.*nlm - sz*z2)));
      val[3*i+1] = -g1*rp*2.*y*(zeta1*x4*x2 + zeta1*y4*y2 - 2.*y2*z2 + y4*(-2. - 0.5*nlm + zeta1*z2) + x4*(6. - 0.5*nlm - iz*y2 + zeta1*z2) + x2*(-iz*y4 + 6.*z2 + y2*(4. + 3.*nlm - sz*z2)));
      val[3*i+2] = -g1*rp*2.*z*(nlm*(-0.5*x4 + 3.*x2*y2 - 0.5*y4) + zeta1*(x4*x2 + x4*(-5.*y2 + z2) + y4*(y2 + z2) + x2*(-5.*y4 - 6.*y2*z2)));
    }
  }
  else if (l1==5 || l1==6)
  {
   //f = r^nlm * P(x,y,z) * exp(-zeta1*r2), with P the real solid harmonic of eval_gh_spd
   // (same sign and ordering as libcint)
   //df/dx = exp(-zeta1*r2) * r^nlm * ((nlm/r2 - 2*zeta1)*x*P + dP/dx), likewise y,z
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;
      double x4 = x2*x2;
      double y4 = y2*y2;
      double z4 = z2*z2;

      double p,px,py,pz;
      if (l1==5)
      {
        if (m1==-5) //y(5x4-10x2y2+y4)
        {
          p  = y*(5.*x4 - 10.*x2*y2 + y4);
          px = 20.*x*y*(x2 - y2);
          py = 5.*(x4 - 6.*x2*y2 + y4);
          pz = 0.;
        }
        else if (m1==-4) //xyz(x2-y2)
        {
          p  = x*y*z*(x2 - y2);
          px = y*z*(3.*x2 - y2);
          py = x*z*(x2 - 3.*y2);
          pz = x*y*(x2 - y2);
        }
        else if (m1==-3) //y(3x2-y2)(9z2-r2)
        {
          p  = y*(-3.*x4 - 2.*x2*y2 + 24.*x2*z2 + y4 - 8.*y2*z2);
          px = 4.*x*y*(-3.*x2 - y2 + 12.*z2);
          py = -3.*x4 - 6.*x2*y2 + 24.*x2*z2 + 5.*y4 - 24.*y2*z2;
          pz = 16.*y*z*(3.*x2 - y2);
        }
        else if (m1==-2) //xyz(3z2-r2)
        {
          p  = x*y*z*(-x2 - y2 + 2.*z2);
          px = y*z*(-3.*x2 - y2 + 2.*z2);
          py = x*z*(-x2 - 3.*y2 + 2.*z2);
          pz = x*y*(-x2 - y2 + 6.*z2);
        }
        else if (m1==-1) //y(21z4-14z2r2+r4)
        {
          p  = y*(x4 + 2.*x2*y2 - 12.*x2*z2 + y4 - 12.*y2*z2 + 8.*z4);
          px = 4.*x*y*(x2 + y2 - 6.*z2);
          py = x4 + 6.*x2*y2 - 12.*x2*z2 + 5.*y4 - 36.*y2*z2 + 8.*z4;
          pz = 8.*y*z*(-3.*x2 - 3.*y2 + 4.*z2);
        }
        else if (m1==0) //z(63z4-70z2r2+15r4)
        {
          p  = z*(15.*x4 + 30.*x2*y2 - 40.*x2*z2 + 15.*y4 - 40.*y2*z2 + 8.*z4);
          px = 20.*x*z*(3.*x2 + 3.*y2 - 4.*z2);
          py = 20.*y*z*(3.*x2 + 3.*y2 - 4.*z2);
          pz = 5.*(3.*x4 + 6.*x2*y2 - 24.*x2*z2 + 3.*y4 - 24.*y2*z2 + 8.*z4);
        }
        else if (m1==1) //x(21z4-14z2r2+r4)
        {
          p  = x*(x4 + 2.*x2*y2 - 12.*x2*z2 + y4 - 12.*y2*z2 + 8.*z4);
          px = 5.*x4 + 6.*x2*y2 - 36.*x2*z2 + y4 - 12.*y2*z2 + 8.*z4;
          py = 4.*x*y*(x2 + y2 - 6.*z2);
          pz = 8.*x*z*(-3.*x2 - 3.*y2 + 4.*z2);
        }
        else if (m1==2) //z(x2-y2)(3z2-r2)
        {
          p  = z*(-x4 + 2.*x2*z2 + y4 - 2.*y2*z2);
          px = 4.*x*z*(-x2 + z2);
          py = 4.*y*z*(y2 - z2);
          pz = -x4 + 6.*x2*z2 + y4 - 6.*y2*z2;
        }
        else if (m1==3) //x(x2-3y2)(9z2-r2)
        {
          p  = x*(-x4 + 2.*x2*y2 + 8.*x2*z2 + 3.*y4 - 24.*y2*z2);
          px = -5.*x4 + 6.*x2*y2 + 24.*x2*z2 + 3.*y4 - 24.*y2*z2;
          py = 4.*x*y*(x2 + 3.*y2 - 12.*z2);
          pz = 16.*x*z*(x2 - 3.*y2);
        }
        else if (m1==4) //z(x4-6x2y2+y4)
        {
          p  = z*(x4 - 6.*x2*y2 + y4);
          px = 4.*x*z*(x2 - 3.*y2);
          py = 4.*y*z*(-3.*x2 + y2);
          pz = x4 - 6.*x2*y2 + y4;
        }
        else //x(x4-10x2y2+5y4)
        {
          p  = x*(x4 - 10.*x2*y2 + 5.*y4);
          px = 5.*(x4 - 6.*x2*y2 + y4);
          py = 20.*x*y*(-x2 + y2);
          pz = 0.;
        }
      }
      else
      {
        if (m1==-6) //xy(3x4-10x2y2+3y4)
        {
          p  = x*y*(3.*x4 - 10.*x2*y2 + 3.*y4);
          px = 3.*y*(5.*x4 - 10.*x2*y2 + y4);
          py = 3.*x*(x4 - 10.*x2*y2 + 5.*y4);
          pz = 0.;
        }
        else if (m1==-5) //yz(5x4-10x2y2+y4)
        {
          p  = y*z*(5.*x4 - 10.*x2*y2 + y4);
          px = 20.*x*y*z*(x2 - y2);
          py = 5.*z*(x4 - 6.*x2*y2 + y4);
          pz = y*(5.*x4 - 10.*x2*y2 + y4);
        }
        else if (m1==-4) //xy(x2-y2)(11z2-r2)
        {
          p  = x*y*(-x4 + 10.*x2*z2 + y4 - 10.*y2*z2);
          px = y*(-5.*x4 + 30.*x2*z2 + y4 - 10.*y2*z2);
          py = x*(-x4 + 10.*x2*z2 + 5.*y4 - 30.*y2*z2);
          pz = 20.*x*y*z*(x2 - y2);
        }
        else if (m1==-3) //yz(3x2-y2)(11z2-3r2)
        {
          p  = y*z*(-9.*x4 - 6.*x2*y2 + 24.*x2*z2 + 3.*y4 - 8.*y2*z2);
          px = 12.*x*y*z*(-3.*x2 - y2 + 4.*z2);
          py = 3.*z*(-3.*x4 - 6.*x2*y2 + 8.*x2*z2 + 5.*y4 - 8.*y2*z2);
          pz = 3.*y*(-3.*x4 - 2.*x2*y2 + 24.*x2*z2 + y4 - 8.*y2*z2);
        }
        else if (m1==-2) //xy(33z4-18z2r2+r4)
        {
          p  = x*y*(x4 + 2.*x2*y2 - 16.*x2*z2 + y4 - 16.*y2*z2 + 16.*z4);
          px = y*(5.*x4 + 6.*x2*y2 - 48.*x2*z2 + y4 - 16.*y2*z2 + 16.*z4);
          py = x*(x4 + 6.*x2*y2 - 16.*x2*z2 + 5.*y4 - 48.*y2*z2 + 16.*z4);
          pz = 32.*x*y*z*(-x2 - y2 + 2.*z2);
        }
        else if (m1==-1) //yz(33z4-30z2r2+5r4)
        {
          p  = y*z*(5.*x4 + 10.*x2*y2 - 20.*x2*z2 + 5.*y4 - 20.*y2*z2 + 8.*z4);
          px = 20.*x*y*z*(x2 + y2 - 2.*z2);
          py = z*(5.*x4 + 30.*x2*y2 - 20.*x2*z2 + 25.*y4 - 60.*y2*z2 + 8.*z4);
          pz = 5.*y*(x4 + 2.*x2*y2 - 12.*x2*z2 + y4 - 12.*y2*z2 + 8.*z4);
        }
        else if (m1==0) //231z6-315z4r2+105z2r4-5r6
        {
          p  = -5.*x4*x2 - 15.*x4*y2 + 90.*x4*z2 - 15.*x2*y4 + 180.*x2*y2*z2 - 120.*x2*z4 - 5.*y4*y2 + 90.*y4*z2 - 120.*y2*z4 + 16.*z4*z2;
          px = 30.*x*(-x4 - 2.*x2*y2 + 12.*x2*z2 - y4 + 12.*y2*z2 - 8.*z4);
          py = 30.*y*(-x4 - 2.*x2*y2 + 12.*x2*z2 - y4 + 12.*y2*z2 - 8.*z4);
          pz = 12.*z*(15.*x4 + 30.*x2*y2 - 40.*x2*z2 + 15.*y4 - 40.*y2*z2 + 8.*z4);
        }
        else if (m1==1) //xz(33z4-30z2r2+5r4)
        {
          p  = x*z*(5.*x4 + 10.*x2*y2 - 20.*x2*z2 + 5.*y4 - 20.*y2*z2 + 8.*z4);
          px = z*(25.*x4 + 30.*x2*y2 - 60.*x2*z2 + 5.*y4 - 20.*y2*z2 + 8.*z4);
          py = 20.*x*y*z*(x2 + y2 - 2.*z2);
          pz = 5.*x*(x4 + 2.*x2*y2 - 12.*x2*z2 + y4 - 12.*y2*z2 + 8.*z4);
        }
        else if (m1==2) //(x2-y2)(33z4-18z2r2+r4)
        {
          p  = x4*x2 + x4*y2 - 16.*x4*z2 - x2*y4 + 16.*x2*z4 - y4*y2 + 16.*y4*z2 - 16.*y2*z4;
          px = 2.*x*(3.*x4 + 2.*x2*y2 - 32.*x2*z2 - y4 + 16.*z4);
          py = 2.*y*(x4 - 2.*x2*y2 - 3.*y4 + 32.*y2*z2 - 16.*z4);
          pz = 32.*z*(-x4 + 2.*x2*z2 + y4 - 2.*y2*z2);
        }
        else if (m1==3) //xz(x2-3y2)(11z2-3r2)
        {
          p  = x*z*(-3.*x4 + 6.*x2*y2 + 8.*x2*z2 + 9.*y4 - 24.*y2*z2);
          px = 3.*z*(-5.*x4 + 6.*x2*y2 + 8.*x2*z2 + 3.*y4 - 8.*y2*z2);
          py = 12.*x*y*z*(x2 + 3.*y2 - 4.*z2);
          pz = 3.*x*(-x4 + 2.*x2*y2 + 8.*x2*z2 + 3.*y4 - 24.*y2*z2);
        }
        else if (m1==4) //(x4-6x2y2+y4)(11z2-r2)
        {
          p  = -x4*x2 + 5.*x4*y2 + 10.*x4*z2 + 5.*x2*y4 - 60.*x2*y2*z2 - y4*y2 + 10.*y4*z2;
          px = 2.*x*(-3.*x4 + 10.*x2*y2 + 20.*x2*z2 + 5.*y4 - 60.*y2*z2);
          py = 2.*y*(5.*x4 + 10.*x2*y2 - 60.*x2*z2 - 3.*y4 + 20.*y2*z2);
          pz = 20.*z*(x4 - 6.*x2*y2 + y4);
        }
        else if (m1==5) //xz(x4-10x2y2+5y4)
        {
          p  = x*z*(x4 - 10.*x2*y2 + 5.*y4);
          px = 5.*z*(x4 - 6.*x2*y2 + y4);
          py = 20.*x*y*z*(-x2 + y2);
          pz = x*(x4 - 10.*x2*y2 + 5.*y4);
        }
        else //x6-15x4y2+15x2y4-y6
        {
          p  = x4*x2 - 15.*x4*y2 + 15.*x2*y4 - y4*y2;
          px = 6.*x*(x4 - 10.*x2*y2 + 5.*y4);
          py = 6.*y*(-5.*x4 + 10.*x2*y2 - y4);
          pz = 0.;
        }
      }

      double g1 = exp(-zeta1*r2);
      double rn = pow(r2,0.5*nlm);
      double c1 = (nlm==0) ? -tz : nlm/r2 - tz; //finite at r=0 for nlm==0

      val[3*i+0] = g1*rn*(c1*x*p + px);
      val[3*i+1] = g1*rn*(c1*y*p + py);
      val[3*i+2] = g1*rn*(c1*z*p + pz);
    }
  }
  else if (l1>6)
  {
    printf("\n ERROR: cannot eval_pd_gh for l1>6 \n");
  }

  #pragma acc parallel loop present(val[0:gs3])
  for (int i=0;i<gs3;i++)
    val[i] *= norm1;

  return;
}

void eval_p_gh(int gs, float* grid, float* val, int n1, int l1, int m1, float norm1, float zeta1)
{
  int gs3 = 3*gs;
  int nlm = n1-l1-1;
  float ntm = 0.5f*nlm-1.;
  float tz = 2.f*zeta1;
  float hz = 3.f*zeta1;
  float fz = 4.f*zeta1;
  float iz = 5.f*zeta1;
  float sz = 6.f*zeta1;
  float ez = 8.f*zeta1;

  if (l1==0)
  {
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float v1 = nlm-2.f*zeta1*r2;

      val[3*i+0] = g1*rp*v1*x;
      val[3*i+1] = g1*rp*v1*y;
      val[3*i+2] = g1*rp*v1*z;
    }
  }
  else if (l1==1)
  {
   //this label differs from the Slater basis,
   // though the ordering is the same (matches eval_gh and eval_pd_gh)
    if (m1==-1) //x
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float v0 = nlm-2.f*zeta1*r2;
      float v1 = 1.f+v0;

      val[3*i+0] = g1*rp*(y2+z2+x2*v1);
      val[3*i+1] = g1*rp*v0*x*y;
      val[3*i+2] = g1*rp*v0*x*z;
    }
    else if (m1==0) //y
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float v0 = nlm-2.f*zeta1*r2;
      float v1 = 1.+v0;

      val[3*i+0] = g1*rp*v0*x*y;
      val[3*i+1] = g1*rp*(x2+z2+y2*v1);
      val[3*i+2] = g1*rp*v0*y*z;
    }
    else //z
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float v0 = nlm-2.f*zeta1*r2;
      float v1 = 1.f+v0;

      val[3*i+0] = g1*rp*v0*x*z;
      val[3*i+1] = g1*rp*v0*y*z;
      val[3*i+2] = g1*rp*(x2+y2+z2*v1);
    }
  }
  else if (l1==2)
  {
    if (m1==-2) //xy
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float v0 = nlm-2.f*zeta1*r2;
      float v1 = 1.f+v0;

      val[3*i+0] = g1*rp*(y2+z2+x2*v1)*y;
      val[3*i+1] = g1*rp*(x2+z2+y2*v1)*x;
      val[3*i+2] = g1*rp*v0*x*y*z;
    }
    else if (m1==-1) //yz
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float v0 = nlm-2.f*zeta1*r2;
      float v1 = 1.f+v0;

      val[3*i+0] = g1*rp*v0*x*y*z;
      val[3*i+1] = g1*rp*(x2+z2+y2*v1)*z;
      val[3*i+2] = g1*rp*(x2+y2+z2*v1)*y;
    }
    else if (m1==0) //z2
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float z4 = z2*z2;
      float x2y2 = x2+y2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float v1 = -2.f-nlm+2.f*zeta1*x2y2;
      float v2 = 1.f-nlm+zeta1*x2y2;
      float v3 = 4.f-nlm+2.f*zeta1*x2y2;
      float v4 = 2.f+nlm-zeta1*x2y2;

      val[3*i+0] = g1*rp*(x2y2*v1 - 2.f*v2*z2 - fz*z4)*x;
      val[3*i+1] = g1*rp*(x2y2*v1 - 2.f*v2*z2 - fz*z4)*y;
      val[3*i+2] = g1*rp*(x2y2*v3 + 2.f*v4*z2 - fz*z4)*z;
    }
    else if (m1==1) //xz
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float v0 = nlm-2.f*zeta1*r2;
      float v1 = 1.f+v0;

      val[3*i+0] = g1*rp*(y2+z2+x2*v1)*z;
      val[3*i+1] = g1*rp*v0*x*y*z;
      val[3*i+2] = g1*rp*(x2+y2+z2*v1)*x;
    }
    else if (m1==2) //x2-y2
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float y2z2 = y2+z2;
      float v0 = 2.+nlm-tz*z2;
      float v1 = 2.-nlm+tz*y2z2;

      val[3*i+0] = g1*rp*(-tz*x2*x2 + 2.f*z2 + x2*v0 + y2*v1)*x;
      val[3*i+1] = g1*rp*(-tz*x2*x2 - 2.f*z2 + x2*(v0-4.f) + y2*(v1-4.f))*y;
      val[3*i+2] = g1*rp*(nlm-tz*r2)*(x-y)*(x+y)*z;
    }
  }
  else if (l1==3)
  {
    if (m1==-3) //(3x2-y2)y
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);

      val[3*i+0] = g1*rp*x*y*(-sz*x4 + 6.f*z2 + x2*(6.f + 3.f*nlm - fz*y2 - sz*z2) +  y2*(6.f - nlm + tz*(y2 + z2)));
      val[3*i+1] = g1*rp*(tz*y2*y4 + x4*(3.f - sz*y2) - 3.f*y2*z2 - y4*(3.f + nlm - tz*z2) + x2*(3.f*z2 + y2*(3.f*nlm - fz*y2 - sz*z2)));
      val[3*i+2] = g1*rp*y*(-3.f*x2 + y2)*z*(-nlm + tz*r2);
      //val[3*i+0] = g1*rp*(-sz*x4 + 6.*z2 + x2*(6. + 3.*nlm - fz*y2 - sz*z2) + y2*(6. - nlm + tz*(y2+z2)))*x*y;
      //val[3*i+1] = g1*rp*(tz*y2*y4 + x4*(3. - sz*y2) - 3.*y2*z2 - y4*(3. + nlm - tz*z2) + x2*(3.*z2 + y2*(3.*nlm - fz*y2 - sz*z2)));
      //val[3*i+2] = g1*rp*y*(-3.*x2 + y2)*z*(-nlm + tz*r2)*y*z;
    }
    else if (m1==-2) //xyz
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float x2y2 = x2+y2;
      float y2z2 = y2+z2;

      val[3*i+0] = g1*rp*(y2 + z2 + x2*(1.f + nlm - tz*r2))*y*z;
      val[3*i+1] = g1*rp*(x2*(1.f - tz*y2) + z2 + y2*(1.f + nlm - tz*y2z2))*x*z;
      val[3*i+2] = g1*rp*(x2 + y2 + (1.f + nlm - tz*x2y2)*z2 - tz*z4)*x*y;
    }
    else if (m1==-1) //(4z2-x2-y2)y
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float x2y2 = x2+y2;

      val[3*i+0] = g1*rp*(x2y2*(-2.f - nlm + tz*x2y2) - 2.f*(1.f - 2.f*nlm + hz*x2y2)*z2 - ez*z4)*x*y;
      val[3*i+1] = g1*rp*(x2y2*(-x2 - (3.f + nlm - tz*x2)*y2 + tz*y4) + (3.f*x2 + (1.f + 4.f*nlm - sz*x2)*y2 - sz*y4)*z2 +  4.f*(1.f - tz*y2)*z4);
      val[3*i+2] = g1*rp*(x2y2*(8.f - nlm + tz*x2y2) + 2.f*(4.f + 2.f*nlm - hz*x2y2)*z2 - ez*z4)*y*z;
    }
    else if (m1==0) //(2z2-3x2-3y2)z
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float x2y2 = x2+y2;

      val[3*i+0] = g1*rp*(3.f*x2y2*(-2.f - nlm + tz*x2y2) + 2.f*(-3.f + nlm + zeta1*x2y2)*z2 - fz*z4)*x*z;
      val[3*i+1] = g1*rp*(3.f*x2y2*(-2.f - nlm + tz*x2y2) + 2.f*(-3.f + nlm + zeta1*x2y2)*z2 - fz*z4)*y*z;
      val[3*i+2] = g1*rp*(-3.f*x2y2*x2y2 + 3.f*x2y2*(1.f - nlm + tz*x2y2)*z2 + 2.f*(3.f + nlm + zeta1*x2y2)*z4 - fz*z4*z2);
    }
    else if (m1==1) //(4z2-x2-y2)x
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float x2y2 = x2+y2;

      val[3*i+0] = g1*rp*(x2y2*(-y2 + x2*(-3.f - nlm + tz*x2y2)) + (3.f*y2 + x2*(1.f + 4.f*nlm - sz*x2y2))*z2 + 4.f*(1.f - tz*x2)*z4);
      val[3*i+1] = g1*rp*(x2y2*(-2.f - nlm + tz*x2y2) - 2.f*(1.f - 2.f*nlm + hz*x2y2)*z2 - ez*z4)*x*y;
      val[3*i+2] = g1*rp*(x2y2*(8.f - nlm + tz*x2y2) + 2.f*(4.f + 2.f*nlm - hz*x2y2)*z2 - ez*z4)*x*z;
    }
    else if (m1==2) //(x2-y2)z
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float x2y2 = x2+y2;
      float y2z2 = y2+z2;

      val[3*i+0] = g1*rp*(-tz*x4 + 2.f*z2 + x2*(2.f + nlm - tz*z2) +  y2*(2.f - nlm + tz*y2z2))*x*z;
      val[3*i+1] = g1*rp*(-tz*x4 - 2.f*z2 + x2*(-2.f + nlm - tz*z2) +  y2*(-2.f - nlm + tz*y2z2))*y*z;
      val[3*i+2] = g1*rp*(x-y)*(x+y)*(x2 + y2 + (1.f + nlm - tz*x2y2)*z2 - tz*z4); //sign fixed
    }
    else if (m1==3) //(x2-3y2)x
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);
      float y2z2 = y2+z2;

      val[3*i+0] = g1*rp*(-tz*x4*x2 - 3.f*y2*y2z2 + x4*(3.f + nlm + fz*y2 - tz*z2) + 3.f*x2*(z2 + y2*(-nlm + tz*y2z2)));
      val[3*i+1] = g1*rp*(-tz*x4 + sz*y4 - 6.f*z2 - 3.f*y2*(2.f + nlm - tz*z2) + x2*(-6.f + nlm + fz*y2 - tz*z2))*x*y;
      val[3*i+2] = g1*rp*x*(x2 - 3.f*y2)*z*(nlm - tz*r2);
    }
  }
  else if (l1==4)
  {
    if (m1==-4) //x*y * (x*x - y*y)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);

      val[3*i+0] = g1*rp*y*(-tz*x4*x2 - y2*(y2 + z2) + x4*(3.f + nlm - tz*z2) +  x2*(3.f*z2 + y2*(2.f - nlm + tz*(y2 + z2))));
      val[3*i+1] = g1*rp*x*(tz*y4*y2 + x4*(1.f - tz*y2) - 3.f*y2*z2 - y4*(3.f + nlm - tz*z2) + x2*(z2 + y2*(-2.f + nlm - tz*z2)));
      val[3*i+2] = g1*rp*x*(x-y)*y*(x+y)*z*(nlm - tz*r2);
    }
    else if (m1==-3) //y*z * (3.*x*x - y*y)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);

      val[3*i+0] = g1*rp*x*y*z*(-sz*x4 + tz*y4 + 6.f*z2 + x2*(6.f + 3.f*nlm - fz*y2 - sz*z2) + y2*(6.f - nlm + tz*z2));
      val[3*i+1] = g1*rp*z*(tz*y4*y2 + x4*(3.f - sz*y2) - 3.f*y2*z2 +  y4*(-3.f - nlm + tz*z2) +  x2*(3.f*z2 + y2*(3.f*nlm - fz*y2 - sz*z2)));
      val[3*i+2] = g1*rp*y*(x4*(3.f - sz*z2) + x2*(2.f*y2 + (3.f + 3.f*nlm - fz*y2)*z2 - sz*z4) + y2*(-y2 + (-1.f - nlm + tz*y2)*z2 + tz*z4));
    }
    else if (m1==-2) //x*y * (6.*z*z - x*x - y*y)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);

      val[3*i+0] = g1*rp*2.f*y*(zeta1*x4*x2 - 0.5f*y4 + 2.5*y2*z2 + 3.f*z4 + x4*(-1.5f - 0.5f*nlm + tz*y2 - iz*z2) + x2*(zeta1*y4 + z2*(1.5f + 3.f*nlm - sz*z2) +  y2*(-2.f - 0.5f*nlm - iz*z2)));
      val[3*i+1] = g1*rp*2.f*x*(zeta1*y4*y2 + x4*(-0.5f + zeta1*y2) + 3.f*z4 + y2*z2*(1.5f + 3.f*nlm - sz*z2) + y4*(-1.5f - 0.5f*nlm - iz*z2) +  x2*(tz*y4 + 2.5f*z2 + y2*(-2.f - 0.5f*nlm - iz*z2)));
      val[3*i+2] = g1*rp*2.f*x*y*z*(zeta1*x4 + zeta1*y4 + z2*(6.f + 3.f*nlm - sz*z2) +  y2*(6.f - 0.5f*nlm - iz*z2) + x2*(6.f - 0.5f*nlm + tz*y2 - iz*z2));
    }
    else if (m1==-1) //y*z * (4.*z*z - 3.*x*x - 3.*y*y)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);

      val[3*i+0] = g1*rp*x*y*z*(sz*x4 + sz*y4 + z2*(-6.f + 4.f*nlm - ez*z2) + y2*(-6.f - 3.f*nlm - tz*z2) + x2*(-6.f - 3.f*nlm + 12.f*zeta1*y2 - tz*z2));
      val[3*i+1] = g1*rp*z*(sz*y4*y2 + x4*(-3.f + sz*y2) + 4.f*z4 + y2*z2*(-5.f + 4.f*nlm - ez*z2) + y4*(-9.f - 3.f*nlm - tz*z2) + x2*(12.f*zeta1*y4 + z2 + y2*(-12.f - 3.f*nlm - tz*z2)));
      val[3*i+2] = g1*rp*y*(-3.f*y4 + y2*(9.f - 3.f*nlm + sz*y2)*z2 + (12.f + 4.f*nlm - tz*y2)*z4 - ez*z4*z2 + x4*(-3.f + sz*z2) + x2*(-6.f*y2 + (9.f - 3.f*nlm + 12.f*zeta1*y2)*z2 - tz*z4));
    }
    else if (m1==0) //(35.*z2*z2 - 30.*z2*r2 + 3.*r2*r2)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);

      val[3*i+0] = g1*rp*x*(-sz*x4*x2 - sz*y4*y2 + z4*(-48.f + 8.f*nlm - 16.f*zeta1*z2) + y2*z2*(-36.f - 24.f*nlm + 32.f*zeta1*z2) + y4*(12.f + 3.f*nlm + 42.f*zeta1*z2) + x4*(12.f + 3.f*nlm - 18.f*zeta1*y2 + 42.f*zeta1*z2) + x2*(-18.f*zeta1*y4 + z2*(-36.f - 24.f*nlm + 32.f*zeta1*z2) +  y2*(24.f + 6.f*nlm + 84.f*zeta1*z2)));
      val[3*i+1] = g1*rp*y*(-sz*x4*x2 - sz*y4*y2 + z4*(-48.f + 8.f*nlm - 16.f*zeta1*z2) + y2*z2*(-36.f - 24.f*nlm + 32.f*zeta1*z2) + y4*(12.f + 3.f*nlm + 42.f*zeta1*z2) + x4*(12.f + 3.f*nlm - 18.f*zeta1*y2 + 42.f*zeta1*z2) + x2*(-18.f*zeta1*y4 + z2*(-36.f - 24.f*nlm + 32.f*zeta1*z2) + y2*(24.f + 6.f*nlm + 84.f*zeta1*z2)));
      val[3*i+2] = g1*rp*z*(-sz*x4*x2 - sz*y4*y2 + z4*(32.f + 8.f*nlm - 16.f*zeta1*z2) + y2*z2*(-16.f - 24.f*nlm + 32.f*zeta1*z2) + y4*(-48.f + 3.f*nlm + 42.f*zeta1*z2) + x4*(-48.f + 3.f*nlm - 18.f*zeta1*y2 + 42.f*zeta1*z2) +  x2*(-18.f*zeta1*y4 + z2*(-16.f - 24.f*nlm + 32.f*zeta1*z2) +  y2*(-96.f + 6.f*nlm + 84.f*zeta1*z2)));
    }
    else if (m1==1) //x*z * (4.*z*z - 3.*x*x - 3.*y*y)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);

      val[3*i+0] = g1*rp*z*(sz*x4*x2 - 3.f*y4 + y2*z2 + 4.f*z4 + x4*(-9.f - 3.f*nlm + 12.f*zeta1*y2 - tz*z2) + x2*(sz*y4 + z2*(-5.f + 4.f*nlm - ez*z2) + y2*(-12.f - 3.f*nlm - tz*z2)));
      val[3*i+1] = g1*rp*x*y*z*(sz*x4 + sz*y4 + z2*(-6.f + 4.f*nlm - ez*z2) + y2*(-6.f - 3.f*nlm - tz*z2) + x2*(-6.f - 3.*nlm + 12.f*zeta1*y2 - tz*z2));
      val[3*i+2] = g1*rp*x*(-3.f*y4 + y2*(9.f - 3.f*nlm + sz*y2)*z2 + (12.f + 4.f*nlm - tz*y2)*z4 - ez*z4*z2 + x4*(-3.f + sz*z2) + x2*(-6.f*y2 + (9.f - 3.f*nlm + 12.f*zeta1*y2)*z2 - tz*z4));
      //val[3*i+0] = g1*rp*z*(sz*x4*x2 - 3.*y4 + y2*z2 + 4.*z4 + x4*(-9. - 3.*nlm + 12.f*zeta1*y2 - tz*z2) + x2*(sz*y4 + z2*(-5. + 4.*nlm - ez*z2) + y2*(-12. - 3.*nlm - tz*z2)));
      //val[3*i+1] = g1*rp*x*y*z*(sz*x4 + sz*y4 + z2*(-6. + 4.*nlm - ez*z2) + y2*(-6. - 3.*nlm - tz*z2) + x2*(-6. - 3.*nlm + 12.f*zeta1*y2 - tz*z2));
      //val[3*i+2] = g1*rp*x*(-3.*y4 + y2*(9. - 3.*nlm + sz*y2)*z2 + (12. + 4.*nlm - tz*y2)*z4 - ez*z4*z2 + x4*(-3. + sz*z2) + x2*(-6.*y2 + (9. - 3.*nlm + 12.f*zeta1*y2)*z2 - tz*z4));
    }
    else if (m1==2) //(x2 - y2) * (6.*z*z - x2 - y2)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);

      val[3*i+0] = g1*rp*2.f*x*(zeta1*x4*x2 + 0.5f*nlm*y4 - zeta1*y4*y2 + y2*(6.f - 3.f*nlm + iz*y2)*z2 + (6.f + sz*y2)*z4 + x4*(-2.f - 0.5f*nlm + zeta1*y2 - iz*z2)+ x2*(-2.*y2 - zeta1*y4 + z2*(4.f + 3.*nlm - sz*z2)));
      val[3*i+1] = g1*rp*2.f*y*(2.f*x2*y2 + 2.f*y4 - 6.f*x2*z2 - 4.f*y2*z2 - 6.f*z4 + nlm*(-0.5f*x4 + 0.5f*y4 + 3.f*x2*z2 - 3.f*y2*z2) + zeta1*(x4*x2 - y4*y2 + 5.f*y4*z2 + 6.f*y2*z4 + x4*(y2 - 5.f*z2) + x2*(-y4 - 6.f*z4)));
      val[3*i+2] = g1*rp*2.f*z*(zeta1*x4*x2 - zeta1*y4*y2 + x4*(6.f - 0.5*nlm + zeta1*y2 - iz*z2) + y4*(-6.f + 0.5f*nlm + iz*z2) + y2*z2*(-6.f - 3.f*nlm + sz*z2) + x2*((6.f + 3.f*nlm)*z2 + zeta1*(-y4 - 6.f*z4)));
    }
    else if (m1==3) //x*z * (x*x - 3.*y*y)
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);

      val[3*i+0] = -g1*rp*2.f*z*(zeta1*x4*x2 + 1.5f*y4 + 1.5f*y2*z2 + x4*(-1.5f - 0.5f*nlm - tz*y2 + zeta1*z2) + x2*(-1.5f*z2 + y2*(1.5f*nlm - hz*y2 - hz*z2)));
      val[3*i+1] = -g1*rp*2.f*x*y*z*(zeta1*x4 - hz*y4 + 3.f*z2 + y2*(3.f + 1.5f*nlm - hz*z2) + x2*(3.f - 0.5f*nlm - tz*y2 + zeta1*z2));
      val[3*i+2] = -g1*rp*2.f*x*(x4*(-0.5f + zeta1*z2) + y2*(1.5f*y2 + (1.5f + 1.5f*nlm - hz*y2)*z2 - hz*z4) + x2*(y2 + (-0.5f - 0.5f*nlm - tz*y2)*z2 + zeta1*z4));
    }
    else if (m1==4) //(x*x * (x*x - 3.*y*y) - y*y * (3.*x*x - y*y))
    #pragma acc parallel loop present(grid[0:6*gs],val[0:gs3])
    for (int i=0;i<gs;i++)
    {
      float x = grid[6*i+0];
      float y = grid[6*i+1];
      float z = grid[6*i+2];
      float r = grid[6*i+3];
      float r2 = r*r;
      float x2 = x*x;
      float y2 = y*y;
      float z2 = z*z;
      float x4 = x2*x2;
      float y4 = y2*y2;
      float z4 = z2*z2;

      float g1 = expf(-zeta1*r2);
      float rp = powf(r2,ntm);

      val[3*i+0] = -g1*rp*2.f*x*(zeta1*x4*x2 + zeta1*y4*y2 + 6.f*y2*z2 + y4*(6.f - 0.5f*nlm + zeta1*z2) + x4*(-2.f - 0.5f*nlm - iz*y2 + zeta1*z2) + x2*(-iz*y4 - 2.f*z2 + y2*(4.f + 3.f*nlm - sz*z2)));
      val[3*i+1] = -g1*rp*2.f*y*(zeta1*x4*x2 + zeta1*y4*y2 - 2.f*y2*z2 + y4*(-2.f - 0.5f*nlm + zeta1*z2) + x4*(6.f - 0.5f*nlm - iz*y2 + zeta1*z2) + x2*(-iz*y4 + 6.f*z2 + y2*(4.f + 3.f*nlm - sz*z2)));
      val[3*i+2] = -g1*rp*2.f*z*(nlm*(-0.5f*x4 + 3.f*x2*y2 - 0.5f*y4) + zeta1*(x4*x2 + x4*(-5.f*y2 + z2) + y4*(y2 + z2) + x2*(-5.f*y4 - 6.f*y2*z2)));
    }
  }
  else if (l1>4)
  {
    printf("\n ERROR: cannot eval_pd_gh for l1>4 \n");
  }

  #pragma acc parallel loop present(val[0:gs3])
  for (int i=0;i<gs3;i++)
    val[i] *= norm1;

  return;
}

#if 0
//positive definite KEO
void eval_pdke_gh(int gs, double* grid, double* val1, int n1, int l1, int m1, double norm1, double zeta1)
{
  int nlm = n1-l1-1;
  int nm = n1-1;

 //s ftns
  if (l1==0)
  {
    #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
    for (int i=0;i<gs;i++)
    {
      double r = grid[6*i+3];
      double r2 = r*r;

      double g2 = exp(-2.*zeta1*r2);
      double rp = pow(r2,nm);
      double v1 = n1-2.*zeta1*r2;

      val1[i] = rp*g2*v1*v1;
    }
  }

 //p ftns
  if (l1==1)
  {
    if (m1==1) //x
    #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;

      double g2 = exp(-2.*zeta1*r2);
      double rp = pow(r2,nm);
      double v1 = 1.+n1-2.*zeta1*r2;

      val1[i] = rp*g2*(y2+z2+x2*v1*v1);
    }

    else if (m1==-1)//y
    #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;

      double g2 = exp(-2.*zeta1*r2);
      double rp = pow(r2,nm);
      double v1 = 1.+n1-2.*zeta1*r2;

      val1[i] = rp*g2*(x2+z2+y2*v1*v1);
    }

    else if (m1==0) //z
    #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
    for (int i=0;i<gs;i++)
    {
      double x = grid[6*i+0];
      double y = grid[6*i+1];
      double z = grid[6*i+2];
      double r = grid[6*i+3];
      double r2 = r*r;
      double x2 = x*x;
      double y2 = y*y;
      double z2 = z*z;

      double g2 = exp(-2.*zeta1*r2);
      double rp = pow(r2,nm);
      double v1 = 1.+n1-2.*zeta1*r2;

      val1[i] = rp*g2*(x2+y2+z2*v1*v1);
    }
  }

  #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
  for (int i=0;i<gs;i++)
    val1[i] *= norm1;

  return;
}
#endif

void eval_gh(int gs, float* grid, float* val1, int l1, int m1, const float norm1, const float zeta1)
{
  #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
  for (int i=0;i<gs;i++)
  {
    float r = grid[6*i+3];
    float g1 = expf(-r*r*zeta1);
    val1[i] = norm1*g1;
  }

 //most l1 values are untested
 //especially l1>=3

  if (l1==0) return;

  if (l1==1)
  {
   //this label differs from the Slater basis,
   // though the ordering is the same
    if (m1==-1)      //px
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        val1[i] *= x;
      }
    }
    else if (m1==0) //py
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float y = grid[6*i+1];
        val1[i] *= y;
      }
    }
    else           //pz
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float z = grid[6*i+2];
        val1[i] *= z;
      }
    }
  }

  else if (l1==2)
  {
    if (m1==-2)      //dxy
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        val1[i] *= x*y;
      }
    }
    else if (m1==-1)      //dyz
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        val1[i] *= y*z;
      }
    }
    else if (m1==0)      //dz2
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        val1[i] *= 3.f*z*z-r*r;
      }
    }
    else if (m1==1)      //dxz
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float z = grid[6*i+2];
        val1[i] *= x*z;
      }
    }
    else if (m1==2)      //dx2-y2
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        val1[i] *= x*x-y*y;
      }
    }
  }

  else if (l1==3)
  {
    if (m1==-3)      //fy(3x2-y2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        val1[i] *= y*(3.f*x*x-y*y);
      }
    }
    else if (m1==-2)      //fxyz
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        val1[i] *= x*y*z;
      }
    }
    else if (m1==-1)      //fy(5z2-r2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        val1[i] *= y*(5.f*z*z-r*r);
      }
    }
    else if (m1==0)      //f5z3-3zr2
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        val1[i] *= z*(5.f*z*z-3.f*r*r);
      }
    }
    else if (m1==1)      //fx(5z2-r2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        val1[i] *= x*(5.f*z*z-r*r);
      }
    }
    else if (m1==2)      //f(x2-y2)z
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        val1[i] *= (x*x-y*y)*z;
      }
    }
    else if (m1==3)      //fx(x2-3y2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        val1[i] *= x*(x*x-3.f*y*y);
      }
    }
  }

 //not tested
  else if (l1==4)
  {
    if (m1==-4)      //g x*y * (x*x - y*y)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        val1[i] *= x*y * (x*x - y*y);
      }
    }
    else if (m1==-3)      //g y*z * (3.f*x*x - y*y)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        val1[i] *= y*z * (3.f*x*x - y*y);
      }
    }
    else if (m1==-2)      //g x*y * (6.f*z*z - x*x - y*y)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        val1[i] *= x*y * (6.f*z*z - x*x - y*y);
      }
    }
    else if (m1==-1)      //g y*z * (4.f*z*z - 3.f*x*x - 3.f*y*y)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        val1[i] *= y*z * (4.f*z*z - 3.f*x*x - 3.f*y*y);
      }
    }
    else if (m1==0)       //g (35.*z2*z2 - 30.*z2*r2 + 3.*r2*r2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float z2 = z*z;
        float r2 = r*r;
        val1[i] *= (35.*z2*z2 - 30.*z2*r2 + 3.*r2*r2);
      }
    }
    else if (m1==1)       //g x*z * (4.*z*z - 3.f*x*x - 3.f*y*y)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        val1[i] *= x*z * (4.*z*z - 3.f*x*x - 3.f*y*y);
      }
    }
    else if (m1==2)       //g (x2 - y2) * (6.f*z*z - x2 - y2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float x2 = x*x;
        float y2 = y*y;
        val1[i] *= (x2 - y2) * (6.f*z*z - x2 - y2);
      }
    }
    else if (m1==3)       //g x*z * (x*x - 3.f*y*y)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        val1[i] *= x*z * (x*x - 3.f*y*y);
      }
    }
    else if (m1==4)       //g (x2 * (x2 - 3.f*y2) - y2 * (3.f*x2 - y2))
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float x2 = x*x;
        float y2 = y*y;
        val1[i] *= (x2 * (x2 - 3.f*y2) - y2 * (3.f*x2 - y2));
      }
    }
  }

 //should have same order as libcint now
  else if (l1==5)
  {
    if (m1==-5)      //h (5.f*x2*x2 - 10.f*x2*y2 + y2*y2)*y
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float x2 = x*x;
        float y2 = y*y;
        val1[i] *= (5.f*x2*x2 - 10.f*x2*y2 + y2*y2)*y; //changed sign (as in eval_gh_spd)
      }
    }
    else if (m1==-4)      //h (y2 - x2)*x*y*z
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float x2 = x*x;
        float y2 = y*y;
        val1[i] *= -(y2 - x2)*x*y*z; //changed sign (as in eval_gh_spd)
      }
    }
   //ordering differed (lower should be +5)
    else if (m1==-3)      //h (x2*x2 - 10.f*x2*y2 + 5.f*y2*y2)*x
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float x2 = x*x;
        float y2 = y*y;
        float z2 = z*z;
        float r2 = r*r;
        val1[i] *= -y * (r2*(3.f*x2-y2) + 9.f*z2*(y2-3.f*x2)); //changed sign (as in eval_gh_spd)
        //val1[i] *= (x2*x2 - 10.f*x2*y2 + 5.f*y2*y2)*x;
      }
    }
   //ordering differed (lower should be +2)
    else if (m1==-2)      //h y * (y2-3.f*x2)*(x2 + y2 - 8.f*z2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float x2 = x*x;
        float y2 = y*y;
        float z2 = z*z;
        float r2 = r*r;
        val1[i] *= x*y*z*(3.f*z2-r2);
        //val1[i] *= y * (y2-3.f*x2)*(x2 + y2 - 8.f*z2);
      }
    }
   //ordering differed (lower should be +4)
    else if (m1==-1)      //h z * (x2*x2 - 6.f*x2*y2 + y2*y2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float z2 = z*z;
        float r2 = r*r;
        val1[i] *= -y * (14.f*r2*z2 - 21.f*z2*z2 - r2*r2); //changed sign (as in eval_gh_spd)
        //val1[i] *= z * (x2*x2 - 6.f*x2*y2 + y2*y2);
      }
    }
   //ordering differed (lower should be -2)
    else if (m1==0)      //h (x2 + y2 - 2.f*z2)*x*y*z
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float z2 = z*z;
        float r2 = r*r;
        val1[i] *= z*(15.f*r2*r2 - 70.f*r2*z2 + 63.f*z2*z2);
        //val1[i] *= (x2 + y2 - 2.f*z2)*x*y*z;
      }
    }
   //ordering differed (lower should be +3??)
    else if (m1==1)      //h x * (x2-3.f*y2)*(x2 + y2 - 8.f*z2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float z2 = z*z;
        float r2 = r*r;
        val1[i] *= -x*(-r2*r2 + 14.f*r2*z2 - 21.f*z2*z2); //changed sign (as in eval_gh_spd)
        //val1[i] *= x * (x2-3.f*y2)*(x2 + y2 - 8.f*z2);
      }
    }
   //ordering differed (lower should be ??)
    else if (m1==2)      //h y * (x2*x2 + y2*y2 - 12.f*y2*z2 + 8.f*z2*z2 + 2.f*x2 * (y2-6.f*z2))
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float z2 = z*z;
        float r2 = r*r;
        val1[i] *= -z * (r2 - 3.f*z2)*(x-y)*(x+y); //changed sign (as in eval_gh_spd)
        //val1[i] *= y * (x2*x2 + y2*y2 - 12.f*y2*z2 + 8.f*z2*z2 + 2.f*x2 * (y2-6.f*z2));
      }
    }
   //ordering differed (lower should be +2)
    else if (m1==3)      //h (x2 - y2) * (x2 + y2 - 2.f*z2) * z
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float x2 = x*x;
        float y2 = y*y;
        float z2 = z*z;
        float r2 = r*r;
        val1[i] *= -x * (r2*(x2-3.f*y2) + 9.f*z2*(3.f*y2-x2)); //changed sign (as in eval_gh_spd)
        //val1[i] *= (x2 - y2) * (x2 + y2 - 2.f*z2) * z;
      }
    }
   //ordering differ (lower should be ??)
    else if (m1==4)      //h z * (15.f*x2*x2 + 15.f*y2*y2 - 40.f*y2*z2 + 8.f*z2*z2 + 10.f*x2 * (3.f*y2 - 4.f*z2))
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float x2 = x*x;
        float y2 = y*y;
        val1[i] *= z * (x2*x2 - 6.f*x2*y2 + y2*y2);
        //val1[i] *= z * (15.f*x2*x2 + 15.f*y2*y2 - 40.f*y2*z2 + 8.f*z2*z2 + 10.f*x2 * (3.f*y2 - 4.f*z2));
      }
    }
   //ordering differed (lower should be ??)
    else if (m1==5)      //h x * (x2*x2 + y2*y2 - 12.f*y2*z2 + 8.f*z2*z2 + 2.f*x2* (y2 - 6.f*z2))
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float x2 = x*x;
        float y2 = y*y;
        val1[i] *= -x * (10.f*x2*y2 - x2*x2 - 5.f*y2*y2); //changed sign (as in eval_gh_spd)
        //val1[i] *= x * (x2*x2 + y2*y2 - 12.f*y2*z2 + 8.f*z2*z2 + 2.f*x2* (y2 - 6.f*z2));
      }
    }
  }

  else if (l1==6) //i functions
  {
   //same sign and ordering as libcint
    if (m1==-6)      //i xy (3x4 - 10x2y2 + 3y4)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float x2 = x*x;
        float y2 = y*y;

        val1[i] *= -x*y*(10.f*x2*y2 - 3.f*x2*x2 - 3.f*y2*y2); //changed sign (libcint/PySCF convention)
      }
    }
    else if (m1==-5)      //i yz (5x4 - 10x2y2 + y4)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float x2 = x*x;
        float y2 = y*y;

        val1[i] *= -y*z * (10.f*x2*y2 - 5.f*x2*x2 - y2*y2); //changed sign (libcint/PySCF convention)
      }
    }
    else if (m1==-4)      //i xy (x2-y2) (11z2 - r2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2]; //was grid[6*i+3] (r)
        float r = grid[6*i+3];
        float x2 = x*x;
        float y2 = y*y;
        float z2 = z*z;
        float r2 = r*r;

        val1[i] *= x*y * (11.f*z2-r2)*(x2-y2); //changed sign
      }
    }
    else if (m1==-3)      //i yz (3x2-y2)(11z2-3r2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float x2 = x*x;
        float y2 = y*y;
        float z2 = z*z;
        float r2 = r*r;

        val1[i] *= -y*z * (3.f*r2-11.f*z2)*(3.f*x2-y2); //changed sign (libcint/PySCF convention)
      }
    }
    else if (m1==-2)      //i xy (r4 - 18r2z2 + 33z4)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float z2 = z*z;
        float r2 = r*r;

        val1[i] *= x*y * (r2*r2 - 18.f*r2*z2 + 33.f*z2*z2);
      }
    }
    else if (m1==-1)      //i yz (33z4 - 30r2z2 + 5r4)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float z2 = z*z;
        float r2 = r*r;

        val1[i] *= -y*z * (30.f*r2*z2 - 5.f*r2*r2 - 33.f*z2*z2); //changed sign (libcint/PySCF convention)
      }
    }
    else if (m1==0)      //i (-5r6 + 105r4z2 - 315r2z4 + 231z6)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float x2 = x*x;
        float y2 = y*y;
        float z2 = z*z; float z4 = z2*z2;
        float r2 = r*r; float r4 = r2*r2;

        val1[i] *= 105.f*r4*z2 - 5.f*r2*r4 - 315.f*r2*z4 + 231.f*z4*z2;
      }
    }
    else if (m1==1)      //i xz (33z4 - 30r2z2 + 5r4)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float x2 = x*x;
        float y2 = y*y;
        float z2 = z*z;
        float r2 = r*r;

        val1[i] *= -x*z * (30.f*r2*z2 - 5.f*r2*r2 - 33.f*z2*z2); //changed sign (libcint/PySCF convention)
      }
    }
    else if (m1==2)      //i (x2-y2) (r4 - 18r2z2 + 33z4)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float x2 = x*x;
        float y2 = y*y;
        float z2 = z*z;
        float r2 = r*r;

        val1[i] *= (x2-y2) * (r2*r2 - 18.f*r2*z2 + 33.f*z2*z2);
      }
    }
    else if (m1==3)      //i xz (x2-3y2)(11z2-3r2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float x2 = x*x;
        float y2 = y*y;
        float z2 = z*z;
        float r2 = r*r;

        val1[i] *= -x*z * (3.f*r2-11.f*z2)*(x2-3.f*y2); //changed sign (libcint/PySCF convention)
      }
    }
    else if (m1==4)      //i (r2(6x2y2-x4-y4) + 11z2(x4-6x2y2+y4))
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float x2 = x*x;
        float y2 = y*y;
        float z2 = z*z;
        float r2 = r*r;

        val1[i] *= (r2-11.f*z2)*(6.f*x2*y2-x2*x2-y2*y2);
      }
    }
    else if (m1==5)      //i xz (x4 - 10x2y2 + 5y4)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float x2 = x*x;
        float y2 = y*y;
        float z2 = z*z;
        float r2 = r*r;

        val1[i] *= -x*z * (10.f*x2*y2-x2*x2-5.f*y2*y2); //changed sign (libcint/PySCF convention)
      }
    }
    else if (m1==6)      //i (x6 -15x4y2 + 15x2y4 - y6)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        float x = grid[6*i+0];
        float y = grid[6*i+1];
        float z = grid[6*i+2];
        float r = grid[6*i+3];
        float x2 = x*x; float x4 = x2*x2;
        float y2 = y*y; float y4 = y2*y2;
        float z2 = z*z;
        float r2 = r*r;

        val1[i] *= x4*x2 + 15.f*x2*(y4-x2*y2) - y4*y2;
      }
    }
  }

  return;
}

//spherical harmonic part of Gaussian ftn
void eval_gh_spd(bool include_r, int gs, double* grid, double* val1, int l1, int m1)
{
 //most l1 values are untested
 //especially l1>=3

  //printf("  eval_gh_spd. inc_r: %i gs: %4i l1: %i m1: %i \n",(int)include_r,gs,l1,m1);

  if (l1==0) return;

  if (l1==1)
  {
   //this ordering differs from the Slater basis
   // and instead follow that of doi: 10.1063/5.0200293
    if (m1==-1)      //px
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        val1[i] *= x;
      }
    }
    else if (m1==0) //py
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double y = grid[6*i+1];
        val1[i] *= y;
      }
    }
    else           //pz
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double z = grid[6*i+2];
        val1[i] *= z;
      }
    }
  }

  else if (l1==2)
  {
    if (m1==-2)      //dxy
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        val1[i] *= x*y;
      }
    }
    else if (m1==-1)      //dyz
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        val1[i] *= y*z;
      }
    }
    else if (m1==0)      //dz2
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        val1[i] *= 3.*z*z-r*r;
      }
    }
    else if (m1==1)      //dxz
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double z = grid[6*i+2];
        val1[i] *= x*z;
      }
    }
    else if (m1==2)      //dx2-y2
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        val1[i] *= x*x-y*y;
      }
    }
  }

  else if (l1==3)
  {
    if (m1==-3)      //fy(3x2-y2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        val1[i] *= y*(3.*x*x-y*y);
      }
    }
    else if (m1==-2)      //fxyz
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        val1[i] *= x*y*z;
      }
    }
    else if (m1==-1)      //fy(5z2-r2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        val1[i] *= y*(5.*z*z-r*r);
      }
    }
    else if (m1==0)      //f5z3-3zr2
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        val1[i] *= z*(5.*z*z-3.*r*r);
      }
    }
    else if (m1==1)      //fx(5z2-r2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        val1[i] *= x*(5.*z*z-r*r);
      }
    }
    else if (m1==2)      //f(x2-y2)z
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        val1[i] *= (x*x-y*y)*z;
      }
    }
    else if (m1==3)      //fx(x2-3y2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        val1[i] *= x*(x*x-3.*y*y);
      }
    }
  }

 //not tested
  else if (l1==4)
  {
    if (m1==-4)      //g x*y * (x*x - y*y)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        val1[i] *= x*y * (x*x - y*y);
      }
    }
    else if (m1==-3)      //g y*z * (3.*x*x - y*y)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        val1[i] *= y*z * (3.*x*x - y*y);
      }
    }
    else if (m1==-2)      //g x*y * (6.*z*z - x*x - y*y)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        val1[i] *= x*y * (6.*z*z - x*x - y*y);
      }
    }
    else if (m1==-1)      //g y*z * (4.*z*z - 3.*x*x - 3.*y*y)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        val1[i] *= y*z * (4.*z*z - 3.*x*x - 3.*y*y);
      }
    }
    else if (m1==0)       //g (35.*z2*z2 - 30.*z2*r2 + 3.*r2*r2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double z2 = z*z;
        double r2 = r*r;
        val1[i] *= (35.*z2*z2 - 30.*z2*r2 + 3.*r2*r2);
      }
    }
    else if (m1==1)       //g x*z * (4.*z*z - 3.*x*x - 3.*y*y)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        val1[i] *= x*z * (4.*z*z - 3.*x*x - 3.*y*y);
      }
    }
    else if (m1==2)       //g (x2 - y2) * (6.*z*z - x2 - y2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double x2 = x*x;
        double y2 = y*y;
        val1[i] *= (x2 - y2) * (6.*z*z - x2 - y2);
      }
    }
    else if (m1==3)       //g x*z * (x*x - 3.*y*y)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        val1[i] *= x*z * (x*x - 3.*y*y);
      }
    }
    else if (m1==4)       //g (x2 * (x2 - 3.*y2) - y2 * (3.*x2 - y2))
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double x2 = x*x;
        double y2 = y*y;
        val1[i] *= (x2 * (x2 - 3.*y2) - y2 * (3.*x2 - y2));
      }
    }
  }

 //should have same order as libcint now
  else if (l1==5)
  {
    if (m1==-5)      //h (5.*x2*x2 - 10.*x2*y2 + y2*y2)*y
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double x2 = x*x;
        double y2 = y*y;
        val1[i] *= (5.*x2*x2 - 10.*x2*y2 + y2*y2)*y; //changed sign
      }
    }
    else if (m1==-4)      //h (y2 - x2)*x*y*z
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double x2 = x*x;
        double y2 = y*y;
        val1[i] *= -(y2 - x2)*x*y*z; //changed sign
      }
    }
   //ordering differed (lower should be +5)
    else if (m1==-3)      //h (x2*x2 - 10.*x2*y2 + 5.*y2*y2)*x
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double x2 = x*x;
        double y2 = y*y;
        double z2 = z*z;
        double r2 = r*r;
        val1[i] *= -y * (r2*(3.*x2-y2) + 9.*z2*(y2-3.*x2)); //changed sign
        //val1[i] *= (x2*x2 - 10.*x2*y2 + 5.*y2*y2)*x;
      }
    }
   //ordering differed (lower should be +2)
    else if (m1==-2)      //h y * (y2-3.*x2)*(x2 + y2 - 8.*z2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double x2 = x*x;
        double y2 = y*y;
        double z2 = z*z;
        double r2 = r*r;
        val1[i] *= x*y*z*(3.*z2-r2);
        //val1[i] *= y * (y2-3.*x2)*(x2 + y2 - 8.*z2);
      }
    }
   //ordering differed (lower should be +4)
    else if (m1==-1)      //h z * (x2*x2 - 6.*x2*y2 + y2*y2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double z2 = z*z;
        double r2 = r*r;
        val1[i] *= -y * (14.*r2*z2 - 21.*z2*z2 - r2*r2); //changed sign
        //val1[i] *= z * (x2*x2 - 6.*x2*y2 + y2*y2);
      }
    }
   //ordering differed (lower should be -2)
    else if (m1==0)      //h (x2 + y2 - 2.*z2)*x*y*z
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double z2 = z*z;
        double r2 = r*r;
        val1[i] *= z*(15.*r2*r2 - 70.*r2*z2 + 63.*z2*z2);
        //val1[i] *= (x2 + y2 - 2.*z2)*x*y*z;
      }
    }
   //ordering differed (lower should be +3??)
    else if (m1==1)      //h x * (x2-3.*y2)*(x2 + y2 - 8.*z2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double z2 = z*z;
        double r2 = r*r;
        val1[i] *= -x*(-r2*r2 + 14.*r2*z2 - 21.*z2*z2); //changed sign
        //val1[i] *= x * (x2-3.*y2)*(x2 + y2 - 8.*z2);
      }
    }
   //ordering differed (lower should be ??)
    else if (m1==2)      //h y * (x2*x2 + y2*y2 - 12.*y2*z2 + 8.*z2*z2 + 2.*x2 * (y2-6.*z2))
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double z2 = z*z;
        double r2 = r*r;
        val1[i] *= -z * (r2 - 3.*z2)*(x-y)*(x+y); //changed sign
        //val1[i] *= y * (x2*x2 + y2*y2 - 12.*y2*z2 + 8.*z2*z2 + 2.*x2 * (y2-6.*z2));
      }
    }
   //ordering differed (lower should be +2)
    else if (m1==3)      //h (x2 - y2) * (x2 + y2 - 2.*z2) * z
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double x2 = x*x;
        double y2 = y*y;
        double z2 = z*z;
        double r2 = r*r;
        val1[i] *= -x * (r2*(x2-3.*y2) + 9.*z2*(3.*y2-x2)); //changed sign
        //val1[i] *= (x2 - y2) * (x2 + y2 - 2.*z2) * z;
      }
    }
   //ordering differ (lower should be ??)
    else if (m1==4)      //h z * (15.*x2*x2 + 15.*y2*y2 - 40.*y2*z2 + 8.*z2*z2 + 10.*x2 * (3.*y2 - 4.*z2))
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double x2 = x*x;
        double y2 = y*y;
        val1[i] *= z * (x2*x2 - 6.*x2*y2 + y2*y2);
        //val1[i] *= z * (15.*x2*x2 + 15.*y2*y2 - 40.*y2*z2 + 8.*z2*z2 + 10.*x2 * (3.*y2 - 4.*z2));
      }
    }
   //ordering differed (lower should be ??)
    else if (m1==5)      //h x * (x2*x2 + y2*y2 - 12.*y2*z2 + 8.*z2*z2 + 2.*x2* (y2 - 6.*z2))
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double x2 = x*x;
        double y2 = y*y;
        val1[i] *= -x * (10.*x2*y2 - x2*x2 - 5.*y2*y2); //changed sign
        //val1[i] *= x * (x2*x2 + y2*y2 - 12.*y2*z2 + 8.*z2*z2 + 2.*x2* (y2 - 6.*z2));
      }
    }
  }

  else if (l1==6) //i functions
  {
   //same sign and ordering as libcint
    if (m1==-6)      //i xy (3x4 - 10x2y2 + 3y4)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double x2 = x*x;
        double y2 = y*y;

        val1[i] *= -x*y*(10.*x2*y2 - 3.*x2*x2 - 3.*y2*y2); //changed sign (libcint/PySCF convention)
      }
    }
    else if (m1==-5)      //i yz (5x4 - 10x2y2 + y4)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double x2 = x*x;
        double y2 = y*y;

        val1[i] *= -y*z * (10.*x2*y2 - 5.*x2*x2 - y2*y2); //changed sign (libcint/PySCF convention)
      }
    }
    else if (m1==-4)      //i xy (x2-y2) (11z2 - r2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2]; //was grid[6*i+3] (r)
        double r = grid[6*i+3];
        double x2 = x*x;
        double y2 = y*y;
        double z2 = z*z;
        double r2 = r*r;

        val1[i] *= x*y * (11.*z2-r2)*(x2-y2); //changed sign
      }
    }
    else if (m1==-3)      //i yz (3x2-y2)(11z2-3r2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double x2 = x*x;
        double y2 = y*y;
        double z2 = z*z;
        double r2 = r*r;

        val1[i] *= -y*z * (3.*r2-11.*z2)*(3.*x2-y2); //changed sign (libcint/PySCF convention)
      }
    }
    else if (m1==-2)      //i xy (r4 - 18r2z2 + 33z4)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double z2 = z*z;
        double r2 = r*r;

        val1[i] *= x*y * (r2*r2 - 18.*r2*z2 + 33.*z2*z2);
      }
    }
    else if (m1==-1)      //i yz (33z4 - 30r2z2 + 5r4)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double z2 = z*z;
        double r2 = r*r;

        val1[i] *= -y*z * (30.*r2*z2 - 5.*r2*r2 - 33.*z2*z2); //changed sign (libcint/PySCF convention)
      }
    }
    else if (m1==0)      //i (-5r6 + 105r4z2 - 315r2z4 + 231z6)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double x2 = x*x;
        double y2 = y*y;
        double z2 = z*z; double z4 = z2*z2;
        double r2 = r*r; double r4 = r2*r2;

        val1[i] *= 105.*r4*z2 - 5.*r2*r4 - 315.*r2*z4 + 231.*z4*z2;
      }
    }
    else if (m1==1)      //i xz (33z4 - 30r2z2 + 5r4)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double x2 = x*x;
        double y2 = y*y;
        double z2 = z*z;
        double r2 = r*r;

        val1[i] *= -x*z * (30.*r2*z2 - 5.*r2*r2 - 33.*z2*z2); //changed sign (libcint/PySCF convention)
      }
    }
    else if (m1==2)      //i (x2-y2) (r4 - 18r2z2 + 33z4)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double x2 = x*x;
        double y2 = y*y;
        double z2 = z*z;
        double r2 = r*r;

        val1[i] *= (x2-y2) * (r2*r2 - 18.*r2*z2 + 33.*z2*z2);
      }
    }
    else if (m1==3)      //i xz (x2-3y2)(11z2-3r2)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double x2 = x*x;
        double y2 = y*y;
        double z2 = z*z;
        double r2 = r*r;

        val1[i] *= -x*z * (3.*r2-11.*z2)*(x2-3.*y2); //changed sign (libcint/PySCF convention)
      }
    }
    else if (m1==4)      //i (r2(6x2y2-x4-y4) + 11z2(x4-6x2y2+y4))
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double x2 = x*x;
        double y2 = y*y;
        double z2 = z*z;
        double r2 = r*r;

        val1[i] *= (r2-11.*z2)*(6.*x2*y2-x2*x2-y2*y2);
      }
    }
    else if (m1==5)      //i xz (x4 - 10x2y2 + 5y4)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double x2 = x*x;
        double y2 = y*y;
        double z2 = z*z;
        double r2 = r*r;

        val1[i] *= -x*z * (10.*x2*y2-x2*x2-5.*y2*y2); //changed sign (libcint/PySCF convention)
      }
    }
    else if (m1==6)      //i (x6 -15x4y2 + 15x2y4 - y6)
    {
     #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
      for (int i=0;i<gs;i++)
      {
        double x = grid[6*i+0];
        double y = grid[6*i+1];
        double z = grid[6*i+2];
        double r = grid[6*i+3];
        double x2 = x*x; double x4 = x2*x2;
        double y2 = y*y; double y4 = y2*y2;
        double z2 = z*z;
        double r2 = r*r;

        val1[i] *= x4*x2 + 15.*x2*(y4-x2*y2) - y4*y2;
      }
    }
  }

  if (include_r)
  {
   #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
    for (int i=0;i<gs;i++)
    {
      double r = grid[6*i+3];
      val1[i] *= pow(r,-l1);
    }
  }

  return;
}

void eval_gh_spd(int gs, double* grid, double* val1, int l1, int m1)
{
 //default is do not divide by r^l
  return eval_gh_spd(0,gs,grid,val1,l1,m1);
}

void eval_ghd(int gs, double* grid, double* val1, int l1, int m1, const double norm1, const double zeta1)
{
  #pragma acc parallel loop present(grid[0:6*gs],val1[0:gs])
  for (int i=0;i<gs;i++)
  {
    double r = grid[6*i+3];
    double g1 = exp(-r*r*zeta1);
    val1[i] = norm1*g1;
  }
  eval_gh_spd(gs,grid,val1,l1,m1);

  return;
}
