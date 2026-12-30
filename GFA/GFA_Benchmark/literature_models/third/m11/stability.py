"""Diagnostic only. Neither changes predictions nor fits parameters."""
from replay import *


def run(out):
    cp='checkpoints/ours(fullmodel)/'
    train=csv('data/train_data.csv').drop(columns=['Dmax','index'])
    test=csv('data/test_data.csv').drop(columns=['Dmax','index'])
    prior=Prior([tuple(row[row>0].index) for _,row in train.iterrows()])
    systems=[tuple(sorted(row[row>0].index)) for _,row in test.iterrows()]
    fractions=[r[list(s)].to_numpy() for (_,r),s in zip(test.iterrows(),systems)]
    net=read_model(cp)
    _,x=inference(prior,net,systems,fractions)
    results=[]
    for seed in range(1,8):
        path=cp+f'xgb_residual_seed{seed}.json'
        ref=csv(cp+f'predictions_residual_stacking_seed{seed}.csv').r_hat.to_numpy()
        probe=[x]
        for sl in [slice(0,32),slice(62,74)]:
            for side in [-np.inf,np.inf]:
                changed=x.copy()
                for _ in range(8):
                    changed[:,sl]=np.nextafter(changed[:,sl],np.float32(side))
                probe.append(changed)
        y=predict_residual(np.vstack(probe),path)[0].reshape(len(probe),-1)
        for i in range(len(ref)):
            results.append(dict(seed=seed,row=i+2,error=abs(y[0,i]-ref[i]),
                                shift_g=max(abs(y[1:3,i]-y[0,i])),shift_t=max(abs(y[3:5,i]-y[0,i])),
                                ref_r=ref[i],base_y=y[0,i],g_minus=y[1,i],g_plus=y[2,i],
                                t_minus=y[3,i],t_plus=y[4,i]))
    df=pd.DataFrame(results)
    df.to_csv(out/'rounding.csv',index=False)
    d=df[df.error>1e-4]
    print('Full-model residuals deviating by > 1e-4 mm:',len(d),
          'of these sensitive to 8 float32 ulps:',sum((d.shift_g>1e-4)|(d.shift_t>1e-4)))


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,required=True)
    run(**vars(parser.parse_args()))
