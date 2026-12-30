import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import java.lang.reflect.Field;
import java.util.stream.IntStream;
import weka.classifiers.Classifier;
import weka.classifiers.trees.RandomForest;
import weka.classifiers.meta.AdditiveRegression;
import weka.core.*;

/** Fit with Maven WEKA 3.7.13 only. Flatten our own in-memory forests into plain numerical arrays.
 * The input protocol never accepts serialized objects, scripts or class names.
 */
public final class Forests {
    static Object get(Object x,String name)throws Exception {
        Class<?> c=x.getClass();
        while(c!=null){
            try{Field f=c.getDeclaredField(name);f.setAccessible(true);return f.get(x);}
            catch(NoSuchFieldException ex){c=c.getSuperclass();}
        }
        throw new IOException(name);
    }
    static final int MAGIC=0x444f3534;
    static final class Forest {
        int[] att,kid,roots;
        double[] value,v1,v2;
        int pos;
        int node(Object t,boolean cls)throws Exception{
            int u=pos++;int i=(int)get(t,"m_Attribute");att[u]=i;
            if(i<0) {
                double[] y=(double[])get(t,"m_ClassDistribution");
                if(y==null)throw new IOException("empty leaf");
                value[u]=y[0];
                if(cls){double sum=y[0]+y[1]+y[2];value[u]/=sum;v1[u]=y[1]/sum;v2[u]=y[2]/sum;}
            }else{
                value[u]=(double)get(t,"m_SplitPoint");Object[] a=(Object[])get(t,"m_Successors");
                if(a.length!=2)throw new IOException("nonbinary node");
                node(a[0],cls);kid[u]=node(a[1],cls);
            }
            return u;
        }
        void allocate(int n,boolean cls){att=new int[n];kid=new int[n];value=new double[n];if(cls){v1=new double[n];v2=new double[n];}}
        Forest(RandomForest rf,boolean cls,int rows)throws Exception{
            Object[] trees=(Object[])get(get(rf,"m_bagger"),"m_Classifiers");
            allocate(trees.length*(2*rows+1),cls);roots=new int[trees.length];
            for(int i=0;i<roots.length;i++)roots[i]=node(get(trees[i],"m_Tree"),cls);
        }
        void write(DataOutputStream w,boolean cls)throws IOException {
            w.writeInt(roots.length); w.writeInt(pos);
            for(int root:roots)w.writeInt(root);
            for(int i=0;i<pos;i++){w.writeInt(att[i]);w.writeInt(kid[i]);w.writeDouble(value[i]);
                if(cls&&att[i]<0){w.writeDouble(v1[i]);w.writeDouble(v2[i]);}}
        }
        Forest(DataInputStream r,boolean cls)throws IOException{
            roots=new int[r.readInt()];pos=r.readInt();allocate(pos,cls);
            for(int i=0;i<roots.length;i++)roots[i]=r.readInt();
            for(int i=0;i<pos;i++){att[i]=r.readInt();kid[i]=r.readInt();value[i]=r.readDouble();
                if(cls&&att[i]<0){v1[i]=r.readDouble();v2[i]=r.readDouble();}}
        }
        int leaf(double[] x,int p){
            while(att[p]>=0)p=x[att[p]]<value[p]?p+1:kid[p];
            return p;
        }
        double mean(double[] x){
            double y=0;
            for(int p:roots)y+=value[leaf(x,p)];
            return y/roots.length;
        }
        void probs(double[] x,double[] dst){
            double a=0,b=0,c=0;
            for(int u:roots){int p=leaf(x,u);a+=value[p];b+=v1[p];c+=v2[p];}
            double z=a+b+c;dst[0]=a/z;dst[1]=b/z;dst[2]=c/z;
        }
    }
    static class Model {
        Forest[] f;double intercept;boolean cls;
        Model(Classifier m,boolean c,Instances train)throws Exception{
            cls=c;
            if(c)f=new Forest[]{new Forest((RandomForest)m,true,train.size())};
            else{
                intercept=((Classifier)get(m,"m_zeroR")).classifyInstance(train.get(0));
                List<?> ls=(List<?>) get(m,"m_Classifiers");f=new Forest[ls.size()];
                for(int i=0;i<ls.size();i++)f[i]=new Forest((RandomForest)ls.get(i),false,train.size());
            }
        }
        void save(String file)throws Exception{
            try(DataOutputStream w=new DataOutputStream(new BufferedOutputStream(new FileOutputStream(file)))){
                w.writeInt(MAGIC);w.writeBoolean(cls);w.writeDouble(intercept);w.writeInt(f.length);
                for(Forest a:f)a.write(w,cls);
            }
        }
        Model(String file)throws Exception{
            try(DataInputStream r=new DataInputStream(new BufferedInputStream(new FileInputStream(file)))){
                if(r.readInt()!=MAGIC)throw new IOException("bad data");
                cls=r.readBoolean();intercept=r.readDouble();f=new Forest[r.readInt()];
                for(int i=0;i<f.length;i++)f[i]=new Forest(r,cls);
                if(r.read()!=-1)throw new IOException("trailing bytes");
            }
        }
        double pred(double[] x){double y=intercept;for(Forest a:f)y+=a.mean(x);return y;}
    }
    static Instances matrix(String fn,boolean cls,boolean train)throws Exception{
        DataInputStream r=new DataInputStream(new BufferedInputStream(new FileInputStream(fn)));
        int n=r.readInt(),d=r.readInt();ArrayList<Attribute> a=new ArrayList<>();
        for(int j=0;j<d;j++)a.add(new Attribute("x"+j));
        a.add(cls?new Attribute("target",Arrays.asList("BMG","Ribbon","None")):new Attribute("target"));
        Instances data=new Instances("data",a,n);data.setClassIndex(d);
        for(int i=0;i<n;i++){
            double[] row=new double[d+1];for(int j=0;j<d;j++)row[j]=r.readDouble();
            row[d]=train?r.readDouble():Double.NaN;data.add(new DenseInstance(1,row));
        }
        if(r.read()!=-1)throw new IOException(fn);r.close();return data;
    }
    static void fit(String[] a)throws Exception{
        boolean c=a[0].equals("G");int seed=Integer.parseInt(a[1]);
        Instances u=matrix(a[2],c,true),v=matrix(a[3],c,false);
        RandomForest rf=new RandomForest();
        rf.setOptions(Utils.splitOptions("-I "+(c?110:80)+" -K "+(c?12:7)+" -S "+seed+" -num-slots "+(c?4:2)));
        Classifier m=rf;
        if(!c){AdditiveRegression ar=new AdditiveRegression();ar.setClassifier(rf);ar.setShrinkage(1.0);ar.setNumIterations(6);m=ar;}
        m.buildClassifier(u);
        Model obj=new Model(m,c,u);obj.save(a[4]);obj=new Model(a[4]);
        double delta=0;
        try(DataOutputStream w=new DataOutputStream(new BufferedOutputStream(new FileOutputStream(a[5])))){
            for(Instances check:new Instances[]{v,u})for(Instance t:check){
                double[] orig=m.distributionForInstance(t),x=t.toDoubleArray(),calc=new double[c?3:1];
                if(c)obj.f[0].probs(x,calc);else calc[0]=obj.pred(x);
                for(int j=0;j<calc.length;j++){delta=Math.max(delta,Math.abs(orig[j]-calc[j]));if(check==v)w.writeDouble(orig[j]);}
            }
        }
        if(!(delta<1.e-10))throw new IOException("WEKA mismatch "+delta);
        System.out.println(a[4]+"\t"+u.size()+"\t"+v.size()+"\t"+obj.f.length+"\t"+delta);
    }
    static void expand(double[] x,double[] g){
        for(int j=0;j<201;j++)g[j]=x[j+6+(j>=194?1:0)+(j>=196?1:0)];
    }
    static void score(String[] a)throws Exception{
        // Model list for each system: four classifiers, four regressions, three plain regressions.
        Model[] models=new Model[11];for(int i=0;i<11;i++)models[i]=new Model(a[i+1]);
        DataInputStream in=new DataInputStream(new BufferedInputStream(System.in,1<<20));
        DataOutputStream out=new DataOutputStream(new BufferedOutputStream(System.out,1<<20));
        for(;;){
            int n=in.readInt();if(n==0)break;
            if(n<0||n>250000)throw new IOException("size");
            double[][] X=new double[n][213],Y=new double[n][19];
            for(int i=0;i<n;i++)for(int j=0;j<209;j++)X[i][j]=in.readDouble();
            IntStream.range(0,(n+127)/128).parallel().forEach(k->{
                double[] g=new double[201],p=new double[3];
                for(int i=128*k;i<Math.min(n,128*(k+1));i++){
                    double[] x=X[i],y=Y[i];expand(x,g);
                    for(int t=0;t<4;t++){
                        models[t].f[0].probs(g,p);int b=0;for(int j=0;j<3;j++){
                            y[t*3+j]=x[210+j]=p[j];if(p[j]>p[b])b=j;
                        }
                        x[209]=b;y[12+t]=models[t+4].pred(x);
                        if(t<3)y[16+t]=models[t+8].pred(x);
                    }
                }
            });
            for(double[] row:Y)for(double v:row)out.writeDouble(v);
            out.flush();
        }
    }
    public static void main(String[] args)throws Exception{
        if(args[0].equals("fit")){
            for(String line:Files.readAllLines(Paths.get(args[1])))if(!line.trim().isEmpty())fit(line.split("\t"));
        }else score(args);
    }
}
