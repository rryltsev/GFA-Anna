import java.io.*;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;

/** Read six numerical LIT04 forest exports. Score only the three original Ward chains. */
public final class WardOnly {
    public static void main(String[] args) throws Exception {
        if (args.length != 7) throw new IOException("expected workers and six model files");
        ForkJoinPool pool = new ForkJoinPool(Integer.parseInt(args[0]));
        Forests.Model[] models = new Forests.Model[6];
        for (int t=0;t<6;t++) {
            models[t]=new Forests.Model(args[t+1]);
            if (models[t].cls != (t<3)) throw new IOException("model type");
        }
        DataInputStream in=new DataInputStream(new BufferedInputStream(System.in,1<<20));
        DataOutputStream out=new DataOutputStream(new BufferedOutputStream(System.out,1<<20));
        out.writeInt(209);
        out.flush();
        for (;;) {
            final int n=in.readInt();
            if (n==0) break;
            if (n<0 || n>40000) throw new IOException("size");
            double[][] X=new double[n][213];
            double[] y=new double[n];
            for (int i=0;i<n;i++) for (int j=0;j<209;j++) X[i][j]=in.readDouble();
            pool.submit(()->IntStream.range(0,(n+127)/128).parallel().forEach(k->{
                double[] g=new double[201],p=new double[3];
                for (int i=k*128;i<Math.min(n,(k+1)*128);i++) {
                    double[] x=X[i];
                    Forests.expand(x,g);
                    for (int t=0;t<3;t++) {
                        models[t].f[0].probs(g,p);
                        int best=0;
                        for (int j=0;j<3;j++) {
                            x[210+j]=p[j];
                            if (p[j]>p[best]) best=j;
                        }
                        x[209]=best;
                        y[i]+=models[t+3].pred(x);
                    }
                }
            })).get();
            for (double v:y) out.writeDouble(v/3.);
            out.flush();
        }
        pool.shutdown();
    }
}
