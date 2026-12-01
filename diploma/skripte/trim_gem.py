#!/usr/bin/env python3
"""Učenje TRIM s tretjo vejo iz značilk celic (privzeto podsistemi Human-GEM), kot notebooks_rnaflux/03_trim_rnaflux.ipynb.

Korak 2 načrta »Načrt: ali tretja veja izboljša napoved RNA« (Claude Doc, 1. 12. 2026). Različica rna_gem_tcr ima
namesto fluksov scFEA (168 modulov) 106 podsistemov Human-GEM, omejenih na reakcije celic T
(preizkus_gem.py: vse_celice/data_gem_podsistemi_T.pkl). Model, izgube, hiperparametri, delitev (izpuščeni bolnik,
njegove celice krvi pred zdravljenjem ostanejo v učni množici) in semena so enaki kot v zvezku, zato je primerjava z
rna_tcr in rna_flux_tcr poštena.

Razlike od zvezka (na izid učenja ne vplivajo, razen zadnje točke, ki doda le vmesna stanja):
  - tretja veja dobi datoteko --tretja (celice × značilke, vrstice poravnane z data_labels.pkl), z-standardizirano
    po stolpcih kot fluksi. Ime veje je --veja (privzeto gem), zato so uteži encoder_gem, decoder_gem in
    mlp_patient_embeddings_gem, ključi v preds.npz pa preds_gem, recon_gem_z in learn_emb_batch_x_gem;
  - RNA PCA se prebere iz data_rna_pca.pkl (tudi zvezek ga ob obstoječem predpomnilniku prebere od tam);
  - brez UMAP in slik (UMAP ne porabi generatorja numpy, kar potrjuje ponovljen paket learn_emb v napoved_rna.py);
  - hitrejši izračun istih količin: povprečja vložitev po vnaprej znanih skupinah (paket learn_emb je fiksen) namesto
    groupby_mean z unique in .tolist() v vsakem koraku, maska diagonale za kontrastno izgubo enkrat namesto
    torch.eye(4096).to(device) v vsakem koraku, preverba NaN v gradientih z eno sinhronizacijo, napovedi brez
    grafa gradientov. Z --preveri-zvezek skripta na istih podatkih požene še kodo iz zvezka in primerja izgube in
    uteži (na CPU se ujemajo do zaokrožitve);
  - vmesno stanje (model, optimizator, položaj nalagalnika, generatorji naključnih števil) vsakih --vmesno korakov
    v vmesno.pt. Z --nadaljuj se učenje po prekinitvi runtime nadaljuje od tam.

Izhod (enak kot v zvezku, v <izhod>/P{bolnik}/seed{seme}/rna_{veja}_tcr/): model.pth, model_step10000.pth,
model_step20000.pth, preds.npz, args.txt, losses.pkl, heldout_meta.json, ter {veja}_standardize.pkl in dnevnik.txt.
Kot v zvezku se zanka izvede za koraka 1 … training_steps + 1; model_step20000.pth je stanje po koraku 20000,
model.pth po zadnjem koraku.

Zagon:
  python trim_gem.py --podatki /content/podatki --tretja /content/podatki/data_gem_podsistemi_T.pkl \
      --bolnik 24 --seme 0 --izhod /content/runs
Mapa --podatki: data_rna_pca.pkl, data_labels.pkl, df_all_tcrs.pkl, tcr_ae/step_50100/data_tcr.pkl.
Za branje data_labels.pkl potrebuje pandas >= 2.3.
"""
import argparse
import hashlib
import json
import os
import pickle
import sys
import time

import numpy as np
import pandas as pd
import sklearn.metrics
import torch
import torch.nn.functional as F
from torch import nn

# --- konfiguracija iz zvezka 03_trim_rnaflux ----------------------------------------------------------------------
TCR_KORAK = 50100
NASTAVITVE = dict(training_steps=20000, batch_size=4096, n_learn_emb_sample=5120, lr=0.001, print_every=100,
                  save_every=10000, n_channels_base=2048, dimz=1024, dim_state_embedding=128, lambda_kl=15,
                  lambda_recon_rna=1, lambda_recon_tretja=1, lambda_recon_tcr=1, lambda_embedding_norm=10,
                  delta_contrastive=10)
ID_NULL_TCR = -1

DNEVNIK = None


def log(*a):
    s = time.strftime('%H:%M:%S ') + ' '.join(str(x) for x in a)
    print(s, flush=True)
    if DNEVNIK is not None:
        with open(DNEVNIK, 'a') as f:
            f.write(s + '\n')


def beri_pkl(pot):
    try:
        return pd.read_pickle(pot)
    except Exception:
        with open(pot, 'rb') as f:
            return pickle.load(f)


def md5(pot):
    h = hashlib.md5()
    with open(pot, 'rb') as f:
        for kos in iter(lambda: f.read(1 << 20), b''):
            h.update(kos)
    return h.hexdigest()


# --- pomožni razredi in funkcije (kot v zvezku) ---------------------------------------------------------------------
class Loader(object):
    def __init__(self, data, shuffle=False):
        self.start = 0
        self.epoch = 0
        self.data = data if type(data) == list else [data]
        if shuffle:
            self.r = list(range(data[0].shape[0]))
            np.random.shuffle(self.r)
            self.data = [x[self.r] for x in self.data]

    def next_batch(self, batch_size=100):
        num_rows = self.data[0].shape[0]
        if self.start + batch_size < num_rows:
            batch = [x[self.start:self.start + batch_size] for x in self.data]
            self.start += batch_size
        else:
            self.epoch += 1
            batch_part1 = [x[self.start:] for x in self.data]
            batch_part2 = [x[:batch_size - (x.shape[0] - self.start)] for x in self.data]
            batch = [np.concatenate([x1, x2], axis=0) for x1, x2 in zip(batch_part1, batch_part2)]
            self.start = batch_size - (num_rows - self.start)
        return batch if len(self.data) > 1 else batch[0]

    def iter_batches(self, batch_size=100):
        num_rows = self.data[0].shape[0]
        end = 0
        if batch_size > num_rows:
            yield self.data if len(self.data) > 1 else self.data[0]
        else:
            for i in range(num_rows // batch_size):
                start, end = i * batch_size, (i + 1) * batch_size
                batch = [x[start:end] for x in self.data]
                yield batch if len(self.data) > 1 else batch[0]
            if end < num_rows:
                batch = [x[end:] for x in self.data]
                yield batch if len(self.data) > 1 else batch[0]


def reparameterize(mu, logvar):
    std = logvar.mul(0.5).exp_()
    eps = std.data.new(std.size()).normal_()
    return eps.mul(std).add_(mu)


class MLP(nn.Module):
    """4-slojni MLP z BatchNorm in LeakyReLU. decoder=True obrne velikosti slojev (kot v zvezku)."""

    def __init__(self, dim_in, dim_out, nbase, decoder=False):
        super().__init__()
        layers = [4, 2, 1] if decoder else [1, 2, 4]
        self.layer1 = nn.Linear(dim_in, nbase // layers[0])
        self.layer2 = nn.Linear(nbase // layers[0], nbase // layers[1])
        self.layer3 = nn.Linear(nbase // layers[1], nbase // layers[2])
        self.out = nn.Linear(nbase // layers[2], dim_out)
        self.bn1 = nn.BatchNorm1d(nbase // layers[0])
        self.bn2 = nn.BatchNorm1d(nbase // layers[1])
        self.bn3 = nn.BatchNorm1d(nbase // layers[2])
        self.act = torch.nn.LeakyReLU()

    def forward(self, x):
        h1 = self.act(self.bn1(self.layer1(x)))
        h2 = self.act(self.bn2(self.layer2(h1)))
        h3 = self.act(self.bn3(self.layer3(h2)))
        return self.out(h3)


class Generator(nn.Module):
    """TRIM VAE s tremi vejami (rna, tretja, tcr). Vrstni red ustvarjanja modulov je enak kot v zvezku."""

    def __init__(self, veje, dims, nbase, dimz, dse, num_patients):
        super().__init__()
        self.veje, self.dimz = list(veje), dimz
        n_cond = 3 * dse
        for b in self.veje:
            setattr(self, f'encoder_{b}', MLP(dims[b] + n_cond, dimz * 2, nbase))
            setattr(self, f'decoder_{b}', MLP(dimz + n_cond, dims[b], nbase, decoder=True))
        self.register_buffer('bloodtumor_embeddings_matrix', torch.zeros(2, dse))
        self.register_buffer('prepost_embeddings_matrix', torch.zeros(2, dse))
        self.register_buffer('patient_embeddings_matrix', torch.zeros(num_patients, dse))
        for b in self.veje:
            setattr(self, f'mlp_patient_embeddings_{b}', MLP(dims[b], dse, nbase))
        self.lrelu = torch.nn.LeakyReLU()

    def forward(self, x, embeddings):
        zs = [getattr(self, f'encoder_{b}')(torch.cat([xb] + embeddings, axis=-1)) for b, xb in zip(self.veje, x)]
        D = self.dimz
        mu = torch.mean(torch.stack([z[:, :D] for z in zs]), 0)
        logvar = torch.mean(torch.stack([z[:, D:] for z in zs]), 0)
        z = reparameterize(mu, logvar)
        shared = torch.cat([z] + embeddings, axis=-1)
        return [getattr(self, f'decoder_{b}')(shared) for b in self.veje], [mu, logvar, zs]

    def sample(self, z, embeddings):
        shared = torch.cat([z] + embeddings, axis=-1)
        return [getattr(self, f'decoder_{b}')(shared) for b in self.veje]


class Skupine:
    """Povprečje vrstic po skupinah z vnaprej znanimi oznakami (kot groupby_mean v zvezku: manjkajoča skupina da 0)."""

    def __init__(self, oznake, n, device):
        oznake = torch.as_tensor(np.asarray(oznake).astype(np.int64), device=device)
        stevec = torch.bincount(oznake, minlength=n).float()
        self.oznake, self.n = oznake, n
        self.stevec = torch.where(stevec > 0, stevec, torch.ones_like(stevec)).unsqueeze(1)

    def __call__(self, value):
        vsota = torch.zeros(self.n, value.shape[1], dtype=value.dtype, device=value.device)
        return vsota.index_add(0, self.oznake, value) / self.stevec


# --- učenje ---------------------------------------------------------------------------------------------------------
def nalozi(args):
    t = time.time()
    oz = beri_pkl(os.path.join(args.podatki, 'data_labels.pkl'))
    col = {k: oz.columns.get_loc(c) for k, c in (('tkivo', 'Tissue'), ('faza', 'Treatment Stage'),
                                                  ('bolnik', 'Patient'), ('tcr', 'CDR3(Beta1)'))}
    x_label = oz.values
    if x_label.dtype == object:
        x_label = x_label.astype(np.int64)
    x_rna = np.asarray(beri_pkl(os.path.join(args.podatki, 'data_rna_pca.pkl')))
    x_tcr = np.asarray(beri_pkl(os.path.join(args.podatki, 'tcr_ae', f'step_{TCR_KORAK}', 'data_tcr.pkl')))
    x_3 = np.asarray(beri_pkl(args.tretja), dtype=np.float32)
    assert x_rna.shape[0] == x_tcr.shape[0] == x_3.shape[0] == x_label.shape[0], \
        (x_rna.shape, x_tcr.shape, x_3.shape, x_label.shape)
    assert (x_label[:, col['tcr']] != ID_NULL_TCR).all(), 'nekatere celice nimajo TCR'
    assert np.isfinite(x_3).all(), 'tretja veja ima neveljavne vrednosti'
    m3, s3 = x_3.mean(axis=0), x_3.std(axis=0) + 1e-8     # kot fluksi v zvezku
    x_3 = (x_3 - m3) / s3
    log(f'Podatki: {x_label.shape[0]} celic, RNA {x_rna.shape[1]}, {args.veja} {x_3.shape[1]} '
        f'(z-standard, mean(x^2)={(x_3 ** 2).mean():.3f}), TCR {x_tcr.shape[1]}, {time.time() - t:.1f} s')
    return dict(x_rna=x_rna, x_3=x_3, x_tcr=x_tcr, x_label=x_label, col=col, std3={'mean': m3, 'std': s3})


def uci(args, D, out, nast):
    device = torch.device(args.naprava if torch.cuda.is_available() or args.naprava == 'cpu' else 'cpu')
    veja = args.veja
    torch.manual_seed(args.seme)
    np.random.seed(args.seme)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(args.seme)

    x_rna, x_3, x_tcr, x_label, col = D['x_rna'], D['x_3'], D['x_tcr'], D['x_label'], D['col']
    num_patients = len(np.unique(x_label[:, col['bolnik']]))
    assert x_label[:, col['bolnik']].max() == num_patients - 1, 'oznake bolnikov niso 0 … n-1'
    heldout = [args.bolnik]
    assert np.isin(x_label[:, col['bolnik']], heldout).sum() > 0, 'izpuščenega bolnika ni v podatkih'
    mask_train = np.logical_or(~np.isin(x_label[:, col['bolnik']], heldout),
                               np.logical_and(x_label[:, col['tkivo']] == 0, x_label[:, col['faza']] == 0))
    log(f'Bolnik {args.bolnik}, seme {args.seme}: učnih celic {mask_train.sum()} / {len(mask_train)}, '
        f'naprava {device}')

    B, dimz = nast['batch_size'], nast['dimz']
    dims = {'rna': x_rna.shape[1], veja: x_3.shape[1], 'tcr': x_tcr.shape[1]}
    G = Generator(['rna', veja, 'tcr'], dims, nast['n_channels_base'], dimz, nast['dim_state_embedding'],
                  num_patients).to(device)
    opt = torch.optim.Adam(list(G.parameters()), lr=nast['lr'])
    load_train = Loader([x_rna[mask_train], x_3[mask_train], x_tcr[mask_train], x_label[mask_train]], shuffle=True)
    load_eval = Loader([x_rna, x_3, x_tcr, x_label], shuffle=False)

    def t32(x):
        return torch.from_numpy(np.asarray(x)).type(torch.FloatTensor).to(device)

    le = load_train.next_batch(nast['n_learn_emb_sample'])
    le_x = [t32(le[0]), t32(le[1]), t32(le[2])]
    le_np = np.asarray(le[3]).astype(np.int64)
    bb = (le_np[:, col['tkivo']] == 0) & (le_np[:, col['faza']] == 0)
    sk_tk = Skupine(le_np[:, col['tkivo']], 2, device)
    sk_fa = Skupine(le_np[:, col['faza']], 2, device)
    sk_bo = Skupine(le_np[bb, col['bolnik']], num_patients, device)
    bb_t = torch.as_tensor(bb, device=device)
    ni_diag = ~torch.eye(B, dtype=torch.bool, device=device)
    log(f'Parametrov: {sum(p.numel() for p in G.parameters()):,}; paket {B}, korakov {nast["training_steps"]}')

    def vlozitve():
        emb = torch.stack([getattr(G, f'mlp_patient_embeddings_{b}')(x) for b, x in zip(G.veje, le_x)]).mean(axis=0)
        G.bloodtumor_embeddings_matrix = sk_tk(emb)
        G.prepost_embeddings_matrix = sk_fa(emb)
        G.patient_embeddings_matrix = sk_bo(emb[bb_t])

    def pogoji(lab):
        return [torch.index_select(G.bloodtumor_embeddings_matrix, 0, lab[:, col['tkivo']]),
                torch.index_select(G.prepost_embeddings_matrix, 0, lab[:, col['faza']]),
                torch.index_select(G.patient_embeddings_matrix, 0, lab[:, col['bolnik']])]

    # nadaljevanje po prekinitvi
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

    lam = [nast['lambda_kl'], nast['lambda_recon_rna'], nast['lambda_recon_tretja'], nast['lambda_recon_tcr'],
           nast['lambda_recon_tcr'], nast['lambda_embedding_norm']]
    imena = ['kl', 'rna', veja, 'tcr_same', 'tcr_diff', 'emb_norm']
    delta = nast['delta_contrastive']
    params = list(G.parameters())
    losses, t = [], time.time()
    t_zacetek = time.time()
    while i_iter <= nast['training_steps']:
        i_iter += 1
        G.train()
        opt.zero_grad()
        bx_rna, bx_3, bx_tcr, blab = load_train.next_batch(B)
        bx = [t32(bx_rna), t32(bx_3), t32(bx_tcr)]
        blab = torch.from_numpy(np.asarray(blab)).type(torch.IntTensor).to(device)

        vlozitve()
        (rec_rna, rec_3, rec_tcr), [mu, logvar, _] = G(x=bx, embeddings=pogoji(blab))

        kl = -(1 + logvar - logvar.exp() - mu.pow(2)).mean()
        loss_rna = ((bx[0] - rec_rna) ** 2).mean()
        loss_3 = ((bx[1] - rec_3) ** 2).mean()
        tcr_id = blab[:, col['tcr']]
        real_same = tcr_id[np.newaxis, :] == tcr_id[:, np.newaxis]
        real_diff = ~real_same
        real_same = torch.logical_and(real_same, ni_diag)
        tcr_dists = torch.cdist(rec_tcr, rec_tcr, p=1)
        loss_tcr_same = tcr_dists[real_same].mean()
        loss_tcr_diff = F.relu(delta - tcr_dists[real_diff]).mean()
        loss_emb_norm = torch.cat([G.bloodtumor_embeddings_matrix ** 2, G.prepost_embeddings_matrix ** 2,
                                   G.patient_embeddings_matrix ** 2]).mean()
        batch_loss_list = [l * v for l, v in zip(lam, [kl, loss_rna, loss_3, loss_tcr_same, loss_tcr_diff,
                                                       loss_emb_norm])]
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
    return G, opt, load_eval, le, mask_train, all_losses, device, vlozitve, pogoji, num_patients


def get_pseudoclones(preds_tcr, x_label, train_mask, dists, thresh, col, tol=.025, max_tries=50):
    """Kot v zvezku (kalibracija praga na celicah izpuščenega bolnika)."""
    num_unique = len(np.unique(x_label[train_mask, col['tcr']]))
    good, tries = False, 0
    while not good:
        pseudo_tcrs = -10 * np.ones(x_label.shape[0])
        curr_tcr_id = 0
        while (pseudo_tcrs == -10).sum() > 0:
            i = np.random.choice(np.argwhere(pseudo_tcrs == -10).flatten())
            mask = np.logical_and(dists[i] < thresh, pseudo_tcrs == -10)
            mask = np.logical_and(mask, x_label[:, col['tkivo']] == x_label[i, col['tkivo']])
            mask = np.logical_and(mask, x_label[:, col['bolnik']] == x_label[i, col['bolnik']])
            pseudo_tcrs[mask] = curr_tcr_id
            curr_tcr_id += 1
        num_unique_preds = len(np.unique(pseudo_tcrs[train_mask]))
        if (1 - tol) * num_unique <= num_unique_preds <= (1 + tol) * num_unique:
            good = True
        else:
            thresh *= .95 if num_unique_preds < num_unique else 1.05
        tries += 1
        if tries >= max_tries:
            break
    log(f'Pseudo klonov: {num_unique_preds} (real: {num_unique}), thresh={thresh:.4f}, tries={tries}')
    return pseudo_tcrs, thresh


def napovedi_in_shrani(args, D, out, nast, G, opt, load_eval, le, mask_train, all_losses, device, vlozitve, pogoji,
                       num_patients):
    veja, col, x_label = args.veja, D['col'], D['x_label']
    t = time.time()
    G.eval()
    pr = {'rna': [], veja: [], 'tcr': []}
    rz = {'rna': [], veja: [], 'tcr': []}
    with torch.no_grad():
        vlozitve()
        for bx_rna, bx_3, bx_tcr, blab in load_eval.iter_batches(batch_size=nast['batch_size']):
            batch_random = torch.from_numpy(np.random.normal(0, 1, [bx_3.shape[0], nast['dimz']])).type(
                torch.FloatTensor).to(device)
            bx = [torch.from_numpy(np.asarray(v)).type(torch.FloatTensor).to(device) for v in (bx_rna, bx_3, bx_tcr)]
            blab = torch.from_numpy(np.asarray(blab)).type(torch.IntTensor).to(device)
            e = pogoji(blab)
            _, [_, _, zs] = G(x=bx, embeddings=e)
            outs = G.sample(z=batch_random, embeddings=e)
            for b, z, o in zip(G.veje, zs, outs):
                rz[b].append(z.cpu().numpy())
                pr[b].append(o.cpu().numpy())
    pr = {b: np.concatenate(v) for b, v in pr.items()}
    rz = {b: np.concatenate(v) for b, v in rz.items()}
    log(f'Napovedi izračunane v {time.time() - t:.1f} s')

    mask_leave_out = np.isin(x_label[:, col['bolnik']], [args.bolnik])
    x_label_ho = x_label[mask_leave_out]
    train_mask_ho = mask_train[mask_leave_out]
    tcr_dists_ho = sklearn.metrics.pairwise_distances(pr['tcr'][mask_leave_out], pr['tcr'][mask_leave_out],
                                                      metric='l1')
    pseudo_ho, thresh_fitted = get_pseudoclones(pr['tcr'][mask_leave_out], x_label_ho, train_mask_ho, tcr_dists_ho,
                                                nast['delta_contrastive'], col)
    del tcr_dists_ho

    torch.save(G.state_dict(), os.path.join(out, 'model.pth'))
    varianta = f'rna_{veja}_tcr'
    config = dict(data_parent_folder=args.podatki, heldout_patient=[args.bolnik], seed=args.seme, variant=varianta,
                  tretja=os.path.basename(args.tretja), tretja_md5=md5(args.tretja),
                  **{k: v for k, v in nast.items() if k not in ('print_every', 'save_every')})
    with open(os.path.join(out, 'args.txt'), 'w') as f:
        json.dump(config, f, indent=2)
    np.savez(os.path.join(out, 'preds.npz'),
             preds_rna=pr['rna'][mask_leave_out], **{f'preds_{veja}': pr[veja][mask_leave_out]},
             preds_tcr=pr['tcr'][mask_leave_out],
             recon_rna_z=rz['rna'][mask_leave_out], **{f'recon_{veja}_z': rz[veja][mask_leave_out]},
             recon_tcr_z=rz['tcr'][mask_leave_out],
             pseudo_tcrs=pseudo_ho, thresh_fitted=thresh_fitted,
             learn_emb_batch_x_rna=np.asarray(le[0], dtype=np.float32),
             **{f'learn_emb_batch_x_{veja}': np.asarray(le[1], dtype=np.float32)},
             learn_emb_batch_tcr=np.asarray(le[2], dtype=np.float32),
             learn_emb_batch_labels=np.asarray(le[3], dtype=np.float32))
    with open(os.path.join(out, 'losses.pkl'), 'wb') as f:
        pickle.dump(all_losses, f)
    with open(os.path.join(out, f'{veja}_standardize.pkl'), 'wb') as f:
        pickle.dump(D['std3'], f)
    meta = {'pid': [int(args.bolnik)], 'seed': int(args.seme), 'variant': varianta,
            'n_train_cells': int(mask_train.sum()), 'n_heldout_cells': int((~mask_train).sum())}
    with open(os.path.join(out, 'heldout_meta.json'), 'w') as f:
        json.dump(meta, f, indent=2)
    if os.path.exists(os.path.join(out, 'vmesno.pt')):
        os.remove(os.path.join(out, 'vmesno.pt'))
    log(f'Shranjeno v {out}: preds_rna {pr["rna"][mask_leave_out].shape}, thresh_fitted {thresh_fitted:.4f}')


# --- primerjava s kodo iz zvezka (za preizkus na majhnih podatkih) --------------------------------------------------
def preveri_zvezek(args, D, nast, n_korakov):
    """Požene izvirno zanko iz zvezka (groupby_mean, torch.eye, check_for_nan) in vrne izgube in uteži."""
    device = torch.device('cpu')
    veja, col = args.veja, D['col']
    torch.manual_seed(args.seme)
    np.random.seed(args.seme)
    x_rna, x_3, x_tcr, x_label = D['x_rna'], D['x_3'], D['x_tcr'], D['x_label']
    num_patients = len(np.unique(x_label[:, col['bolnik']]))
    mask_train = np.logical_or(~np.isin(x_label[:, col['bolnik']], [args.bolnik]),
                               np.logical_and(x_label[:, col['tkivo']] == 0, x_label[:, col['faza']] == 0))

    def numpy2torch(x, type=torch.FloatTensor):
        return torch.from_numpy(x).type(type).to(device)

    def groupby_mean(value, labels, num_labels):
        for i_pid in range(num_labels):
            if (labels == i_pid).sum() == 0:
                value = torch.cat([value, torch.zeros_like(value[0])[np.newaxis, :]], axis=0)
                labels = torch.cat([labels, torch.Tensor([i_pid]).to(device)], axis=0)
        uniques = labels.unique().tolist()
        key_val = {key: val for key, val in zip(uniques, range(len(uniques)))}
        labels_idx = torch.LongTensor(list(map(key_val.get, labels.tolist()))).to(device)
        labels_idx = labels_idx.view(labels_idx.size(0), 1).expand(-1, value.size(1))
        unique_labels, labels_count = labels_idx.unique(dim=0, return_counts=True)
        result = torch.zeros_like(unique_labels, dtype=torch.float).scatter_add_(0, labels_idx, value)
        return result / labels_count.float().unsqueeze(1)

    B = nast['batch_size']
    dims = {'rna': x_rna.shape[1], veja: x_3.shape[1], 'tcr': x_tcr.shape[1]}
    G = Generator(['rna', veja, 'tcr'], dims, nast['n_channels_base'], nast['dimz'], nast['dim_state_embedding'],
                  num_patients).to(device)
    opt = torch.optim.Adam(list(G.parameters()), lr=nast['lr'])
    load_train = Loader([x_rna[mask_train], x_3[mask_train], x_tcr[mask_train], x_label[mask_train]], shuffle=True)
    le = load_train.next_batch(nast['n_learn_emb_sample'])
    le_x = [numpy2torch(le[0]), numpy2torch(le[1]), numpy2torch(le[2])]
    le_lab = numpy2torch(le[3])
    le_bb = torch.logical_and(le_lab[:, col['tkivo']] == 0, le_lab[:, col['faza']] == 0)
    izgube = []
    for i_iter in range(1, n_korakov + 1):
        G.train()
        opt.zero_grad()
        bx_rna, bx_3, bx_tcr, blab = load_train.next_batch(B)
        bx_rna, bx_3, bx_tcr = numpy2torch(bx_rna), numpy2torch(bx_3), numpy2torch(bx_tcr)
        blab = numpy2torch(blab, type=torch.IntTensor)
        emb = torch.stack([getattr(G, f'mlp_patient_embeddings_{b}')(x) for b, x in zip(G.veje, le_x)]).mean(axis=0)
        G.bloodtumor_embeddings_matrix = groupby_mean(emb, le_lab[:, col['tkivo']], 2)
        G.prepost_embeddings_matrix = groupby_mean(emb, le_lab[:, col['faza']], 2)
        G.patient_embeddings_matrix = groupby_mean(emb[le_bb], le_lab[le_bb, col['bolnik']], num_patients)
        e = [torch.index_select(G.bloodtumor_embeddings_matrix, 0, blab[:, col['tkivo']].type(torch.int32)),
             torch.index_select(G.prepost_embeddings_matrix, 0, blab[:, col['faza']].type(torch.int32)),
             torch.index_select(G.patient_embeddings_matrix, 0, blab[:, col['bolnik']].type(torch.int32))]
        (rec_rna, rec_3, rec_tcr), [mu, logvar, _] = G(x=[bx_rna, bx_3, bx_tcr], embeddings=e)
        kl = -(1 + logvar - logvar.exp() - mu.pow(2)).mean()
        loss_rna = ((bx_rna - rec_rna) ** 2).mean()
        loss_3 = ((bx_3 - rec_3) ** 2).mean()
        real_same = blab[:, col['tcr']][np.newaxis, :] == blab[:, col['tcr']][:, np.newaxis]
        real_diff = ~real_same
        real_same = torch.logical_and(real_same, torch.eye(B).to(device) == 0)
        tcr_dists = torch.cdist(rec_tcr, rec_tcr, p=1)
        loss_tcr_same = tcr_dists[real_same].mean()
        loss_tcr_diff = F.relu(nast['delta_contrastive'] - tcr_dists[real_diff]).mean()
        loss_emb_norm = torch.cat([G.bloodtumor_embeddings_matrix ** 2, G.prepost_embeddings_matrix ** 2,
                                   G.patient_embeddings_matrix ** 2]).mean()
        bl = [nast['lambda_kl'] * kl, nast['lambda_recon_rna'] * loss_rna, nast['lambda_recon_tretja'] * loss_3,
              nast['lambda_recon_tcr'] * loss_tcr_same, nast['lambda_recon_tcr'] * loss_tcr_diff,
              nast['lambda_embedding_norm'] * loss_emb_norm]
        total = torch.mean(torch.stack(bl))
        izgube.append(total.item())
        total.backward()
        for name, param in G.named_parameters():
            if param.grad is not None and torch.isnan(param.grad).any():
                raise Exception('NaN v gradientih!')
        opt.step()
        opt.zero_grad()
    return izgube, {k: v.detach().clone() for k, v in G.state_dict().items()}


def main():
    global DNEVNIK
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--podatki', required=True)
    ap.add_argument('--tretja', required=True, help='pkl z značilkami tretje veje (celice × značilke)')
    ap.add_argument('--veja', default='gem')
    ap.add_argument('--bolnik', type=int, required=True)
    ap.add_argument('--seme', type=int, required=True)
    ap.add_argument('--izhod', required=True)
    ap.add_argument('--naprava', default='cuda:0')
    ap.add_argument('--koraki', type=int, default=None, help='namesto 20000 (za merjenje hitrosti)')
    ap.add_argument('--vmesno', type=int, default=1000, help='vmesno stanje vsakih toliko korakov (0 = nikoli)')
    ap.add_argument('--nadaljuj', action='store_true')
    ap.add_argument('--brez-napovedi', action='store_true', help='samo učenje (za merjenje hitrosti)')
    ap.add_argument('--ustavi-pri', type=int, default=0, help='samo preizkus nadaljevanja: prekini po tem koraku')
    ap.add_argument('--preveri-zvezek', type=int, default=0, metavar='N',
                    help='samo preizkus: N korakov te kode in kode iz zvezka na CPU, primerjava izgub in uteži')
    ap.add_argument('--majhen', action='store_true', help='samo preizkus: majhne dimenzije modela in paketa')
    a = ap.parse_args()

    nast = dict(NASTAVITVE)
    if a.majhen:
        nast.update(n_channels_base=64, dimz=16, dim_state_embedding=8, batch_size=256,
                    save_every=40, print_every=10)
    if a.koraki is not None:
        nast['training_steps'] = a.koraki
    out = os.path.join(a.izhod, f'P{a.bolnik}', f'seed{a.seme}', f'rna_{a.veja}_tcr')
    os.makedirs(out, exist_ok=True)
    DNEVNIK = os.path.join(out, 'dnevnik.txt')
    log('Zagon:', ' '.join(sys.argv[1:]))
    log(f'torch {torch.__version__}, CUDA {torch.cuda.is_available()}'
        + (f' ({torch.cuda.get_device_name(0)})' if torch.cuda.is_available() else ''))
    D = nalozi(a)

    if a.preveri_zvezek:
        a.naprava = 'cpu'
        izv_izgube, izv_utezi = preveri_zvezek(a, D, nast, a.preveri_zvezek)
        nast_t = dict(nast, training_steps=a.preveri_zvezek - 1, print_every=10 ** 9, save_every=10 ** 9)
        a.vmesno = 0
        G, *_, all_losses, _, _, _, _ = uci(a, D, out, nast_t)
        nase = {k: v.detach() for k, v in G.state_dict().items()}
        r_izg = max(abs(x - y) / max(abs(y), 1e-12) for x, y in zip(all_losses, izv_izgube))
        r_ut = max(float((nase[k].float() - izv_utezi[k].float()).abs().max()) for k in izv_utezi)
        log(f'Preverba z zvezkom ({len(all_losses)} korakov): največja relativna razlika izgub {r_izg:.2e}, '
            f'največja razlika uteži {r_ut:.2e}')
        log('izgube (ta koda):', [round(x, 6) for x in all_losses[:5]], '… (zvezek):',
            [round(x, 6) for x in izv_izgube[:5]])
        return

    rez = uci(a, D, out, nast)
    if a.brez_napovedi:
        return
    napovedi_in_shrani(a, D, out, nast, *rez)
    log('KONEC')


if __name__ == '__main__':
    main()
