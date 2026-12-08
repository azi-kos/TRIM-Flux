#!/usr/bin/env python3
"""Učenje TRIM samo z vejo TCR (različica tcr, brez RNA in fluksov): ablacija napovedi klonske ekspanzije.

Vprašanje (Aljaž, 7. 12. 2026): koliko napovedi klonske ekspanzije modela TRIM ostane, če model vidi samo TCR.
Model, izgube, hiperparametri, delitev (izpuščeni bolnik, njegove celice krvi pred zdravljenjem ostanejo v učni
množici) in semena so enaki kot v notebooks/03_trim*.ipynb in trim_gem.py. Razlika je samo, da ima generator eno
vejo: enkoder in dekoder TCR ter MLP za vložitve pogojev iz TCR. Izgube so KL, kontrastni izgubi TCR (isti klon
blizu, različna klona vsaj delta_contrastive narazen) in norma vložitev; skupna izguba je njihovo povprečje, kot v
notebooks_flux/03_trim_flux.ipynb, kjer je veja manj kot v rna_flux_tcr. Loader premeša indekse učnih celic z
np.random pred vsem drugim, zato sta paket learn_emb in vrstni red paketov pri istem semenu enaka kot pri rna_tcr
(preizkus: --preveri-paket).

Vhod modela je vložitev TCR iz avtokodirnika (tcr_ae/step_50100/data_tcr.pkl), ki je enaka za vse celice z istim
zaporedjem TCR, in vložitve pogojev (tkivo, faza, bolnik). Model torej ne vidi ničesar, kar bi celice istega klona
v istem pogoju razlikovalo; številčnost klona lahko »vidi« le prek števila enakih vhodov.

Po učenju (kot zvezek 03) izračuna z celic izpuščenega bolnika (recon_tcr_z), napovedi TCR iz z ~ N(0, I) in prag
psevdoklonov (get_pseudoclones) ter zapiše model.pth, model_step10000.pth, model_step20000.pth, preds.npz, args.txt,
losses.pkl, heldout_meta.json in dnevnik.txt v <izhod>/P{bolnik}/seed{seme}/tcr/. Ekspanzijo nato oceni
ekspanzija_mc.py (postopek iz zvezka 04, večkrat ponovljen).

Zagon:
  python trim_tcr.py --podatki /content/podatki --bolnik 23 --seme 0 --izhod /content/tcr/runs
Mapa --podatki: data_labels.pkl in tcr_ae/step_50100/data_tcr.pkl. Za branje data_labels.pkl potrebuje
pandas >= 2.3. Z --vmesno (privzeto vsakih 1000 korakov) shranjuje vmesno.pt, z --nadaljuj nadaljuje po prekinitvi.
"""
import argparse
import json
import os
import pickle
import sys
import time

import numpy as np
import sklearn.metrics
import torch
import torch.nn.functional as F

SKRIPTE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SKRIPTE)
import trim_gem as tg  # noqa: E402  (Loader, Generator, Skupine, get_pseudoclones, nastavitve iz zvezka)

VARIANTA = 'tcr'
VEJE = ['tcr']


def log(*a):
    tg.log(*a)


def nalozi(podatki):
    t = time.time()
    oz = tg.beri_pkl(os.path.join(podatki, 'data_labels.pkl'))
    col = {k: oz.columns.get_loc(c) for k, c in (('tkivo', 'Tissue'), ('faza', 'Treatment Stage'),
                                                  ('bolnik', 'Patient'), ('tcr', 'CDR3(Beta1)'))}
    x_label = oz.values
    if x_label.dtype == object:
        x_label = x_label.astype(np.int64)
    pot_tcr = os.path.join(podatki, 'tcr_ae', f'step_{tg.TCR_KORAK}', 'data_tcr.pkl')
    x_tcr = np.asarray(tg.beri_pkl(pot_tcr))
    assert x_tcr.shape[0] == x_label.shape[0], (x_tcr.shape, x_label.shape)
    assert (x_label[:, col['tcr']] != tg.ID_NULL_TCR).all(), 'nekatere celice nimajo TCR'
    assert np.isfinite(x_tcr).all(), 'vložitve TCR imajo neveljavne vrednosti'
    # opis vhoda: koliko različnih vložitev je glede na število klonov (CDR3β)
    kloni = x_label[:, col['tcr']]
    _, prva = np.unique(kloni, return_index=True)
    n_vlozitev = len(np.unique(np.round(x_tcr.astype(np.float64), 6), axis=0))
    _, inv = np.unique(kloni, return_inverse=True)
    razpon = np.zeros(len(prva))
    np.maximum.at(razpon, inv.ravel(), np.abs(x_tcr - x_tcr[prva][inv.ravel()]).max(1))
    log(f'Podatki: {x_label.shape[0]} celic, TCR {x_tcr.shape[1]} ({x_tcr.dtype}), klonov (CDR3β) {len(prva)}, '
        f'različnih vložitev TCR {n_vlozitev}, klonov z več vložitvami {(razpon > 1e-6).sum()}, '
        f'{time.time() - t:.1f} s')
    return dict(x_tcr=x_tcr, x_label=x_label, col=col, md5_tcr=tg.md5(pot_tcr))


def maska_ucna(x_label, col, bolnik):
    return np.logical_or(~np.isin(x_label[:, col['bolnik']], [bolnik]),
                         np.logical_and(x_label[:, col['tkivo']] == 0, x_label[:, col['faza']] == 0))


def uci(args, D, out, nast):
    device = torch.device(args.naprava if torch.cuda.is_available() or args.naprava == 'cpu' else 'cpu')
    torch.manual_seed(args.seme)
    np.random.seed(args.seme)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(args.seme)

    x_tcr, x_label, col = D['x_tcr'], D['x_label'], D['col']
    num_patients = len(np.unique(x_label[:, col['bolnik']]))
    assert x_label[:, col['bolnik']].max() == num_patients - 1, 'oznake bolnikov niso 0 … n-1'
    assert np.isin(x_label[:, col['bolnik']], [args.bolnik]).sum() > 0, 'izpuščenega bolnika ni v podatkih'
    mask_train = maska_ucna(x_label, col, args.bolnik)
    log(f'Bolnik {args.bolnik}, seme {args.seme}: učnih celic {mask_train.sum()} / {len(mask_train)}, '
        f'naprava {device}')

    B, dimz = nast['batch_size'], nast['dimz']
    G = tg.Generator(VEJE, {'tcr': x_tcr.shape[1]}, nast['n_channels_base'], dimz, nast['dim_state_embedding'],
                     num_patients).to(device)
    opt = torch.optim.Adam(list(G.parameters()), lr=nast['lr'])
    load_train = tg.Loader([x_tcr[mask_train], x_label[mask_train]], shuffle=True)
    load_eval = tg.Loader([x_tcr, x_label], shuffle=False)

    def t32(x):
        return torch.from_numpy(np.asarray(x)).type(torch.FloatTensor).to(device)

    le = load_train.next_batch(nast['n_learn_emb_sample'])
    le_x = [t32(le[0])]
    le_np = np.asarray(le[1]).astype(np.int64)
    bb = (le_np[:, col['tkivo']] == 0) & (le_np[:, col['faza']] == 0)
    sk_tk = tg.Skupine(le_np[:, col['tkivo']], 2, device)
    sk_fa = tg.Skupine(le_np[:, col['faza']], 2, device)
    sk_bo = tg.Skupine(le_np[bb, col['bolnik']], num_patients, device)
    bb_t = torch.as_tensor(bb, device=device)
    ni_diag = ~torch.eye(B, dtype=torch.bool, device=device)
    n_bo = len(np.unique(le_np[bb, col['bolnik']]))
    log(f'Parametrov: {sum(p.numel() for p in G.parameters()):,}; paket {B}, korakov {nast["training_steps"]}; '
        f'v paketu learn_emb celic BB {bb.sum()} od {n_bo} bolnikov (izpuščeni: {(le_np[bb, col["bolnik"]] == args.bolnik).sum()})')

    def vlozitve():
        emb = torch.stack([G.mlp_patient_embeddings_tcr(le_x[0])]).mean(axis=0)
        G.bloodtumor_embeddings_matrix = sk_tk(emb)
        G.prepost_embeddings_matrix = sk_fa(emb)
        G.patient_embeddings_matrix = sk_bo(emb[bb_t])

    def pogoji(lab):
        return [torch.index_select(G.bloodtumor_embeddings_matrix, 0, lab[:, col['tkivo']]),
                torch.index_select(G.prepost_embeddings_matrix, 0, lab[:, col['faza']]),
                torch.index_select(G.patient_embeddings_matrix, 0, lab[:, col['bolnik']])]

    f_vmesno = os.path.join(out, 'vmesno.pt')
    i_iter, all_losses = 0, []
    if args.nadaljuj and os.path.exists(f_vmesno):
        st = torch.load(f_vmesno, map_location='cpu', weights_only=False)
        G.load_state_dict(st['model'])
        opt.load_state_dict(st['opt'])
        i_iter, all_losses = st['i_iter'], st['all_losses']
        load_train.start, load_train.epoch = st['loader_start'], st['loader_epoch']
        torch.set_rng_state(st['rng_torch'])
        if torch.cuda.is_available() and st.get('rng_cuda') is not None:
            torch.cuda.set_rng_state_all(st['rng_cuda'])
        np.random.set_state(st['rng_numpy'])
        log(f'Nadaljujem od koraka {i_iter}')

    lam = [nast['lambda_kl'], nast['lambda_recon_tcr'], nast['lambda_recon_tcr'], nast['lambda_embedding_norm']]
    imena = ['kl', 'tcr_same', 'tcr_diff', 'emb_norm']
    delta = nast['delta_contrastive']
    params = list(G.parameters())
    losses, t = [], time.time()
    t_zacetek = time.time()
    while i_iter <= nast['training_steps']:
        i_iter += 1
        G.train()
        opt.zero_grad()
        bx_tcr, blab = load_train.next_batch(B)
        bx = [t32(bx_tcr)]
        blab = torch.from_numpy(np.asarray(blab)).type(torch.IntTensor).to(device)

        vlozitve()
        (rec_tcr,), [mu, logvar, _] = G(x=bx, embeddings=pogoji(blab))

        kl = -(1 + logvar - logvar.exp() - mu.pow(2)).mean()
        tcr_id = blab[:, col['tcr']]
        real_same = tcr_id[np.newaxis, :] == tcr_id[:, np.newaxis]
        real_diff = ~real_same
        real_same = torch.logical_and(real_same, ni_diag)
        tcr_dists = torch.cdist(rec_tcr, rec_tcr, p=1)
        loss_tcr_same = tcr_dists[real_same].mean()
        loss_tcr_diff = F.relu(delta - tcr_dists[real_diff]).mean()
        loss_emb_norm = torch.cat([G.bloodtumor_embeddings_matrix ** 2, G.prepost_embeddings_matrix ** 2,
                                   G.patient_embeddings_matrix ** 2]).mean()
        batch_loss_list = [l * v for l, v in zip(lam, [kl, loss_tcr_same, loss_tcr_diff, loss_emb_norm])]
        total_loss = torch.mean(torch.stack(batch_loss_list))
        losses.append(total_loss.item())
        all_losses.append(losses[-1])

        total_loss.backward()
        if torch.stack([torch.isnan(p.grad).any() for p in params if p.grad is not None]).any():
            raise RuntimeError(f'NaN v gradientih pri koraku {i_iter}')
        opt.step()
        opt.zero_grad()

        if i_iter % nast['print_every'] == 0:
            log('{:>5}: avg loss: {:.3f} ({:.1f} s)'.format(i_iter, np.mean(losses), time.time() - t))
            if i_iter % (10 * nast['print_every']) == 0:
                log('       ' + '  '.join(f'{n}={v.item():.3f}' for n, v in zip(imena, batch_loss_list)))
            t, losses = time.time(), []
        if i_iter % nast['save_every'] == 0:
            torch.save(G.state_dict(), os.path.join(out, 'model.pth'))
            torch.save(G.state_dict(), os.path.join(out, f'model_step{i_iter}.pth'))
            log(f'Model shranjen pri koraku {i_iter}.')
        if args.vmesno and i_iter % args.vmesno == 0 and i_iter <= nast['training_steps']:
            torch.save({'model': G.state_dict(), 'opt': opt.state_dict(), 'i_iter': i_iter,
                        'all_losses': all_losses, 'loader_start': load_train.start,
                        'loader_epoch': load_train.epoch, 'rng_torch': torch.get_rng_state(),
                        'rng_cuda': torch.cuda.get_rng_state_all() if torch.cuda.is_available() else None,
                        'rng_numpy': np.random.get_state()}, f_vmesno + '.tmp')
            os.replace(f_vmesno + '.tmp', f_vmesno)
        if args.ustavi_pri and i_iter == args.ustavi_pri:
            raise SystemExit(f'preizkus: prekinjeno po koraku {i_iter}')
    trajanje = time.time() - t_zacetek
    log(f'Učenje končano ({trajanje / 60:.1f} min, {trajanje / max(len(all_losses), 1) * 1000:.0f} ms na korak v '
        f'tem zagonu).')
    return G, load_eval, le, mask_train, all_losses, device, vlozitve, pogoji


def napovedi_in_shrani(args, D, out, nast, G, load_eval, le, mask_train, all_losses, device, vlozitve, pogoji):
    col, x_label = D['col'], D['x_label']
    t = time.time()
    G.eval()
    pr, rz = [], []
    with torch.no_grad():
        vlozitve()
        for bx_tcr, blab in load_eval.iter_batches(batch_size=nast['batch_size']):
            batch_random = torch.from_numpy(np.random.normal(0, 1, [bx_tcr.shape[0], nast['dimz']])).type(
                torch.FloatTensor).to(device)
            bx = [torch.from_numpy(np.asarray(bx_tcr)).type(torch.FloatTensor).to(device)]
            blab = torch.from_numpy(np.asarray(blab)).type(torch.IntTensor).to(device)
            e = pogoji(blab)
            _, [_, _, zs] = G(x=bx, embeddings=e)
            (out_tcr,) = G.sample(z=batch_random, embeddings=e)
            rz.append(zs[0].cpu().numpy())
            pr.append(out_tcr.cpu().numpy())
    pr, rz = np.concatenate(pr), np.concatenate(rz)
    log(f'Napovedi izračunane v {time.time() - t:.1f} s')

    mask_leave_out = np.isin(x_label[:, col['bolnik']], [args.bolnik])
    x_label_ho = x_label[mask_leave_out]
    train_mask_ho = mask_train[mask_leave_out]
    tcr_dists_ho = sklearn.metrics.pairwise_distances(pr[mask_leave_out], pr[mask_leave_out], metric='l1')
    pseudo_ho, thresh_fitted = tg.get_pseudoclones(pr[mask_leave_out], x_label_ho, train_mask_ho, tcr_dists_ho,
                                                   nast['delta_contrastive'], col)
    del tcr_dists_ho

    torch.save(G.state_dict(), os.path.join(out, 'model.pth'))
    config = dict(data_parent_folder=args.podatki, heldout_patient=[args.bolnik], seed=args.seme, variant=VARIANTA,
                  data_tcr_md5=D['md5_tcr'], **{k: v for k, v in nast.items() if k not in ('print_every', 'save_every')})
    with open(os.path.join(out, 'args.txt'), 'w') as f:
        json.dump(config, f, indent=2)
    np.savez(os.path.join(out, 'preds.npz'),
             preds_tcr=pr[mask_leave_out], recon_tcr_z=rz[mask_leave_out],
             pseudo_tcrs=pseudo_ho, thresh_fitted=thresh_fitted,
             learn_emb_batch_tcr=np.asarray(le[0], dtype=np.float32),
             learn_emb_batch_labels=np.asarray(le[1], dtype=np.float32))
    with open(os.path.join(out, 'losses.pkl'), 'wb') as f:
        pickle.dump(all_losses, f)
    meta = {'pid': [int(args.bolnik)], 'seed': int(args.seme), 'variant': VARIANTA,
            'n_train_cells': int(mask_train.sum()), 'n_heldout_cells': int((~mask_train).sum())}
    with open(os.path.join(out, 'heldout_meta.json'), 'w') as f:
        json.dump(meta, f, indent=2)
    if os.path.exists(os.path.join(out, 'vmesno.pt')):
        os.remove(os.path.join(out, 'vmesno.pt'))
    log(f'Shranjeno v {out}: recon_tcr_z {rz[mask_leave_out].shape}, thresh_fitted {thresh_fitted:.4f}')


def preveri_paket(D, bolnik, seme, n):
    """Paket learn_emb pri istem semenu je isti kot pri rna_tcr (indeksi kot ponovi_learn_emb v napoved_rna.py)."""
    x_label, col = D['x_label'], D['col']
    ucna = maska_ucna(x_label, col, bolnik)
    np.random.seed(seme)
    r = list(range(int(ucna.sum())))
    np.random.shuffle(r)
    idx_rna_tcr = np.flatnonzero(ucna)[np.asarray(r[:n])]
    np.random.seed(seme)
    load = tg.Loader([D['x_tcr'][ucna], x_label[ucna]], shuffle=True)
    _, lab = load.next_batch(n)
    ok = np.array_equal(lab, x_label[idx_rna_tcr])
    log(f'Preverba paketa learn_emb (bolnik {bolnik}, seme {seme}): {"enak kot pri rna_tcr" if ok else "RAZLIČEN"}')
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--podatki', required=True)
    ap.add_argument('--bolnik', type=int, required=True)
    ap.add_argument('--seme', type=int, required=True)
    ap.add_argument('--izhod', required=True)
    ap.add_argument('--naprava', default='cuda:0')
    ap.add_argument('--koraki', type=int, default=None, help='namesto 20000 (za merjenje hitrosti)')
    ap.add_argument('--vmesno', type=int, default=1000, help='vmesno stanje vsakih toliko korakov (0 = nikoli)')
    ap.add_argument('--nadaljuj', action='store_true')
    ap.add_argument('--brez-napovedi', action='store_true', help='samo učenje (za merjenje hitrosti)')
    ap.add_argument('--ustavi-pri', type=int, default=0, help='samo preizkus nadaljevanja: prekini po tem koraku')
    ap.add_argument('--preveri-paket', action='store_true', help='samo preverba paketa learn_emb proti rna_tcr')
    ap.add_argument('--majhen', action='store_true', help='samo preizkus: majhne dimenzije modela in paketa')
    a = ap.parse_args()

    nast = dict(tg.NASTAVITVE)
    nast.pop('lambda_recon_rna')
    nast.pop('lambda_recon_tretja')
    if a.majhen:
        nast.update(n_channels_base=64, dimz=16, dim_state_embedding=8, batch_size=256,
                    save_every=40, print_every=10)
    if a.koraki is not None:
        nast['training_steps'] = a.koraki
    out = os.path.join(a.izhod, f'P{a.bolnik}', f'seed{a.seme}', VARIANTA)
    os.makedirs(out, exist_ok=True)
    tg.DNEVNIK = os.path.join(out, 'dnevnik.txt')
    log('Zagon:', ' '.join(sys.argv[1:]))
    log(f'torch {torch.__version__}, CUDA {torch.cuda.is_available()}'
        + (f' ({torch.cuda.get_device_name(0)})' if torch.cuda.is_available() else ''))
    D = nalozi(a.podatki)
    if a.preveri_paket:
        ok = preveri_paket(D, a.bolnik, a.seme, nast['n_learn_emb_sample'])
        sys.exit(0 if ok else 1)
    rez = uci(a, D, out, nast)
    if a.brez_napovedi:
        return
    napovedi_in_shrani(a, D, out, nast, *rez)
    log('KONEC')


if __name__ == '__main__':
    main()
