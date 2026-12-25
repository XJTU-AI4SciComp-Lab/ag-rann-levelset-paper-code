extern "C" __global__ void predict(double *out, const double *x, const double *q, int count)
{
    const int j=blockIdx.x*blockDim.x+threadIdx.x;
    if(j>=count)return;
    const double t=x[j],a=x[j+count],b=x[j+2*count],p=x[j+3*count],r=x[j+4*count];
    double f=0.,g=0.;
    #pragma unroll 2
    for(int k=0;k<4000;k++){
        const double *w=q+8*k;
        double z=t*w[0]+a*w[1]+b*w[2]+p*w[3]+r*w[4]+w[5];
        double h=exp(-0.5*z*z);
        f+=h*w[6];g+=h*w[7];
    }
    out[j]=f;
    out[j+count]=g;
}
