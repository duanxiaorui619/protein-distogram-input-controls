"""Optional single-run retraining. Never writes to the distributed weights."""
from model import (FlexModel, kw, optim, dataset, to_batch, masked_dist_loss, eval_model,
                   format_metrics, BASE_THRESHOLDS, ROOT, torch, np, random, Path)
import argparse
import json

def fit(n, mode, seed, epochs, directory, device, architecture='pairtrack', dry=False):
    if architecture == 'base' and n != 1024:
        raise ValueError('Base was evaluated only at the historical training size.')
    groups,labels = dataset()
    train = groups['train'][:n]
    torch.manual_seed(seed)
    random.seed(seed)
    np.random.seed(seed)
    model = FlexModel(**kw) if architecture == 'pairtrack' else FlexModel()
    model = model.to(device)
    assert sum(p.numel() for p in model.parameters()) == (203597 if architecture=='pairtrack' else 88362)
    optimizer = torch.optim.AdamW(model.parameters(), **optim)
    if not dry:
        directory = directory.resolve()
        if ROOT == directory or ROOT in directory.parents:
            raise ValueError('Choose a fresh output folder outside S5.')
        directory.mkdir(exist_ok=False, parents=True)
        config=dict(train_n=n,model=architecture,mode=mode,seed=seed,epochs=epochs,
                    device=device,torch=str(torch.__version__),numpy=np.__version__)
        (directory/'run.json').write_text(json.dumps(config,indent=2),encoding='utf8')
    for epoch in range(1,epochs+1):
        model.train()
        order=list(range(n))
        random.Random(seed+epoch).shuffle(order)
        losses=[]
        for start in range(0,n,4):
            optimizer.zero_grad(set_to_none=True)
            for index in order[start:start+4]:
                record=train[index]
                out=model(**to_batch([record],mode,device))
                xyz,mask=labels[record['sample_id']]
                aux=out['contact_logits'][0] if architecture=='pairtrack' else None
                loss=masked_dist_loss(out['logits'][0],out['eligible_pair_mask'][0],
                    torch.from_numpy(xyz).to(device),torch.from_numpy(mask).to(device),
                    BASE_THRESHOLDS,aux)
                assert torch.isfinite(loss)
                losses.append(loss.item())
                if not dry:
                    (loss/4).backward()
            if dry:
                print('PASS input and objective check, four training chains, no parameter update',np.mean(losses))
                return
            torch.nn.utils.clip_grad_norm_(model.parameters(),1.,error_if_nonfinite=True)
            optimizer.step()
        info=dict(epoch=epoch,updates=epoch*n//4,training_loss=float(np.mean(losses)))
        if epoch%5==0:
            dev=eval_model(model,groups['dev'],labels,BASE_THRESHOLDS,mode,device)
            info['dev_macro_NLL']=format_metrics(dev)['macro_NLL']
        print(info,flush=True)
        with (directory/'curve.jsonl').open('a',encoding='utf8') as f:
            f.write(json.dumps(info)+'\n')
    np.savez_compressed(directory/'endpoint.npz',
            **{k:v.detach().cpu().numpy() for k,v in model.state_dict().items()})

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--n',type=int,choices=[1024,1536],default=1536)
    cli.add_argument('--mode',choices=['fullAA','constant'],default='fullAA')
    cli.add_argument('--seed',type=int,choices=[20261023,20261024,20261025],default=20261023)
    cli.add_argument('--epochs',type=int,choices=[20,40],default=20)
    cli.add_argument('--model',choices=['pairtrack','base'],default='pairtrack')
    cli.add_argument('--device',choices=['cuda','cpu'],default='cuda')
    group=cli.add_mutually_exclusive_group(required=True)
    group.add_argument('--check',action='store_true',help='Calculate four losses without updating any parameters.')
    group.add_argument('--out',type=Path,help='New directory outside S5. Runs a complete fit.')
    a=cli.parse_args()
    fit(a.n,a.mode,a.seed,a.epochs,a.out,a.device,a.model,a.check)
