import java.io.*;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;

/** Compare direct Ward, classifier calls and regression on cached classifier outputs. */
public final class Shared {
    public static void main(String[] args) throws Exception {
        if (args.length != 7) throw new IOException("workers and six exports required");
        ForkJoinPool pool=new ForkJoinPool(Integer.parseInt(args[0]));
        Forests.Model[] models=new Forests.Model[6];
        for (int t=0;t<6;t++) {
            models[t]=new Forests.Model(args[t+1]);
            if (models[t].cls != (t<3)) throw new IOException("type");
        }
        DataInputStream in=new DataInputStream(new BufferedInputStream(System.in,1<<20));
        DataOutputStream out=new DataOutputStream(new BufferedOutputStream(System.out,1<<20));
        out.writeInt(209);
        out.flush();
        double[][] cached=null,probs=null;
        for (;;) {
            final int n=in.readInt();
            if (n==0) break;
            final int mode=in.readInt(); // 0: all stages, 1: cache GFA, 2: regress retained indices
            if (n<1 || n>40000 || mode<0 || mode>2) throw new IOException("operation");
            final double[][] x=new double[n][],p=new double[n][];
            if (mode==2) {
                if (cached==null) throw new IOException("no cache");
                for (int i=0;i<n;i++) {
                    int j=in.readInt();
                    x[i]=cached[j];p[i]=probs[j];
                }
                cached=null;probs=null;
            } else {
                for (int i=0;i<n;i++) {
                    x[i]=new double[213];p[i]=new double[9];
                    for (int j=0;j<209;j++) x[i][j]=in.readDouble();
                }
                cached=(mode==1?x:null);probs=(mode==1?p:null);
            }
            double[] y=new double[n];
            pool.submit(()->IntStream.range(0,(n+127)/128).parallel().forEach(k->{
                double[] g=new double[201],dst=new double[3];
                for (int i=k*128;i<Math.min(n,(k+1)*128);i++) {
                    if (mode!=2) Forests.expand(x[i],g);
                    for (int t=0;t<3;t++) {
                        if (mode!=2) {
                            models[t].f[0].probs(g,dst);
                            for(int j=0;j<3;j++) p[i][3*t+j]=dst[j];
                        }
                        if (mode==1) y[i]+=p[i][3*t];
                        else {
                            int best=0;
                            for(int j=0;j<3;j++){
                                x[i][210+j]=p[i][3*t+j];
                                if (p[i][3*t+j]>p[i][3*t+best]) best=j;
                            }
                            x[i][209]=best;
                            y[i]+=models[t+3].pred(x[i]);
                        }
                    }
                }
            })).get();
            for(double v:y) out.writeDouble(v/3.);
            out.flush();
        }
        pool.shutdown();
    }
}
