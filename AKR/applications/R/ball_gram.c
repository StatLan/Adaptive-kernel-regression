/* Sum the closed-ball weights for the three kernels. */
void ball_gram3(int *pn,int *pm,int *r,double *suf,double *w,
               double *a,double *b,double *c) {
  int n=*pn,m=*pm;
  for(int j=0;j<n;j++) {
    double *aa=a+j*n,*bb=b+j*n,*cc=c+j*n;
    for(int k=0;k<m;k++){
      int *q=r+k*n, v=q[j];
      double *p=suf+k*m,t=w[k];
      for(int i=0;i<=j;i++){
        int l=q[i]>v?q[i]:v;
        double s=p[l], z=(double)(m-1-l);
        aa[i]+=z*t;bb[i]+=s;cc[i]+=s*t;
      }
    }
  }
  for(int j=0;j<n;j++) for(int i=0;i<j;i++){
    int h=i+n*j, g=j+n*i;
    a[g]=a[h]; b[g]=b[h]; c[g]=c[h];
  }
}
