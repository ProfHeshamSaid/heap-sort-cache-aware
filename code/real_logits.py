# next-token logits of GPT-2 small for 30 contexts from distinct Brown-corpus files
import sys, zipfile, re, numpy as np, torch
from transformers import GPT2Config, GPT2LMHeadModel
from transformers.models.gpt2.tokenization_gpt2 import GPT2Tokenizer
torch.set_num_threads(1)
tok = GPT2Tokenizer(sys.argv[2], sys.argv[3])
import pickle, collections
class U(pickle.Unpickler):                      # legacy checkpoint: only tensors may be rebuilt
    store = {}
    def find_class(self, mod, name):
        if (mod, name) == ('collections', 'OrderedDict'): return collections.OrderedDict
        if (mod, name) == ('torch._utils', '_rebuild_tensor_v2'): return lambda st, off, size, stride, *a: (st, off, size, stride)
        if mod == 'torch' and name in ('FloatStorage', 'ByteStorage'): return name
        raise pickle.UnpicklingError(mod + '.' + name)
    def persistent_load(self, pid): self.store[pid[2]] = (pid[1], pid[4]); return pid[2]
f = open(sys.argv[1], 'rb')
for _ in range(3): U(f).load()                  # magic number, protocol, system info
obj = U(f).load(); keys = U(f).load(); data = {}
for k in keys:
    n = int(np.frombuffer(f.read(8), '<i8')[0]); ty = U.store[k][0]; dt = {'FloatStorage': '<f4', 'ByteStorage': 'u1'}[ty]
    data[k] = np.frombuffer(f.read(n * np.dtype(dt).itemsize), dt)
sd = {k: torch.as_strided(torch.from_numpy(data[v[0]].copy()), v[2], v[3], v[1]) for k, v in obj.items()}
m = GPT2LMHeadModel(GPT2Config()); r = m.transformer.load_state_dict(sd, strict=False); print(r); m.tie_weights(); m.eval()
z = zipfile.ZipFile(sys.argv[4]); names = sorted(n for n in z.namelist() if re.search(r'brown/c[a-r]\d\d$', n)); print(len(names))
rng = np.random.default_rng(2026); pick = rng.choice(len(names), 30, replace=False); out = []; import time; ts=[]
for p in pick:
    t = z.read(names[p]).decode('latin1'); w = [x.rsplit('/', 1)[0] for x in t.split()]
    s = re.sub(r" ([.,;:?!)])", r"\1", ' '.join(w)).replace("`` ", '"').replace(" ''", '"')
    ids = tok(s)['input_ids'][:128]
    with torch.no_grad():
        c = m(torch.tensor([ids[:-1]]), use_cache=True); t0=time.perf_counter(); g = m(torch.tensor([ids[-1:]]), past_key_values=c.past_key_values); ts.append(time.perf_counter()-t0)
    out.append(g.logits[0, -1].numpy().astype('<f4'))
    if len(out) <= 3: print(names[p], repr(tok.decode(ids[-12:])), '->', [tok.decode([i]) for i in np.argsort(-out[-1])[:5]])
np.stack(out).tofile(sys.argv[5]); print(np.stack(out).shape, 'one decoding step, 1 thread, median ms', np.median(ts)*1e3)
