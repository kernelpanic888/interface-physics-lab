"""Append-only research reader recovery and IPD-09 update."""
from pathlib import Path
import json,csv,html
ROOT=Path(__file__).resolve().parents[1]
BASE='https://github.com/kernelpanic888/interface-physics-lab/blob/main/'
def bi(ru,en,tag='p',cls=''):
 return f'<{tag} class="{cls}" data-ru="{html.escape(ru,quote=True)}" data-en="{html.escape(en,quote=True)}">{html.escape(ru)}</{tag}>'
def chart(rows,title):
 colors=['#76f6a5','#f5c27b','#7bc8ed','#ff8a91','#c49bff','#fff']
 text=f'<svg class="chart" viewBox="0 0 850 350" role="img" aria-label="{html.escape(title)}"><title>{html.escape(title)}</title>'
 for y in range(6):
  yy=275-y*45;text+=f'<path d="M65 {yy}H820" stroke="#28493a"/><text x="20" y="{yy+5}" fill="#a1b5aa">{y/5:.1f}</text>'
 for x in range(0,101,20):
  text+=f'<text x="{65+x*7.5}" y="293" fill="#a1b5aa" text-anchor="middle" font-size="11">{x/100:g}</text>'
 text+='<text x="65" y="22" fill="#a1b5aa" font-size="12">D · x = nominal index / 100</text>'
 for i,method in enumerate(dict.fromkeys(r['method'] for r in rows)):
  rr=sorted([r for r in rows if r['method']==method],key=lambda r:int(r['index'])); color=colors[i%len(colors)]
  pts=' '.join(f'{65+int(r["index"])*7.5:.2f},{275-float(r["local_D"])*225:.2f}' for r in rr)
  text+=f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="2"/><text x="{65+(i%3)*250}" y="{305+(i//3)*20}" fill="{color}" font-size="12">{method}</text>'
 return text+'</svg>'
def table(rows):
 h='<div class="tablewrap"><table><tr>'+bi('Сеть','Network','th')+bi('Метод','Method','th')+bi('Слабый−средний','Weak−middle','th')+bi('Сильный−средний','Strong−middle','th')+'<th>PASS</th></tr>'
 for r in rows:h+=f'<tr><td>{r["network"]}</td><td>{r["method"]}</td><td>{r["weak_minus_middle"]:.6f}</td><td>{r["strong_minus_middle"]:.6f}</td><td>{r["passed"]}</td></tr>'
 return h+'</table></div>'
def link(path,label):return f'<a href="{BASE+path}">{label}</a>'
def insert(base,addition):return base.replace('<section id="sources">',addition+'<section id="sources">')
def main():
 source=ROOT/'reader/history/v0.10-original.html';base=source.read_text();audit=json.load(open(ROOT/'evidence/IPD-08/verification.json'))
 sec='<section id="ipd08"><div class="tag">19 / IPD-08 · archive audit · 2026-12-03</div>'+bi('Спектр наблюдаемости: критерий зависит от метода','Observability spectrum: criterion depends on method','h2')
 sec+=bi('4/4 основных контраста и 16/16 контрастов условного семейства прошли; общий критерий FAIL: 20/24. Pearson и попарная VAR не прошли слабый−средний контраст на обеих сетях.','Primary contrasts 4/4 and conditional family 16/16 pass; method-general criterion FAIL: 20/24. Pearson and pairwise VAR fail weak−middle on both networks.')
 sec+=bi('Пересчитаны 1212 средних D из 458136 парных оценок; все решения совпали с архивом. Это проверка сохранённых оценок, а не новый полный запуск предикторов.','Recomputed 1212 mean D values from 458136 pair scores; all decisions match the archive. This audits archived scores, not a new complete predictor run.')
 rows=list(csv.DictReader((ROOT/'evidence/IPD-08/metrics.csv').open()))
 for n in ('R11','R12'):sec+=f'<h3>{n}</h3>'+chart([r for r in rows if r['network']==n],n+' IPD-08 unsmoothed full grid')
 contrasts=[dict(network=n,method=m,**v) for m,d in audit['decisions'].items() for n,v in d.items()];sec+=table(contrasts)
 sec+=bi('Граница: известный граф используется для оценки. Зависимые рёбра, один аппарат, непроверенный порядок каналов. Причинность и универсальный закон не установлены.','Boundary: known graph used for evaluation. Dependent edges, one apparatus, unverified channel order. Causality and a universal law are not established.','div','boundary')
 sec+=bi('Исходная v0.11 не найдена. Эта редакция реконструирована из неизменной v0.10 и проверенного архива IPD-08; совпадение с прежним ридером не утверждается.','Original v0.11 not recovered. This edition is reconstructed from unchanged v0.10 and verified IPD-08 archive; identity with the prior reader is not claimed.','div','boundary')
 sec+='<p>'+link('experiments/IPD-08/RESULT-R11-R12.md','Result / limits')+' · '+link('evidence/IPD-08/verification.json','Archive verification')+' · '+link('evidence/IPD-08/IPD-08-20261202T232349Z-16604.zip','Original ZIP')+'</p></section>'
 v11=insert(base,sec).replace('v0.10','v0.11-reconstructed').replace('IPD-01–07','IPD-01–08')
 v11=v11.replace('</nav>','<a href="#ipd08" data-ru="19 Спектр наблюдаемости" data-en="19 Observability spectrum">19 Спектр наблюдаемости</a></nav>')
 # Preserve wording of original version in recovery notices.
 v11=v11.replace('неизменной v0.11-reconstructed','неизменной v0.10').replace('unchanged v0.11-reconstructed','unchanged v0.10')
 recovered=ROOT/'reader/history/v0.11-reconstructed.html'
 if not recovered.exists(): recovered.write_text(v11)
 sec9='<section id="ipd09"><div class="tag">20 / IPD-09 · conditioning audit</div>'+bi('Обусловленность и регуляризация','Conditioning and regularization','h2')
 sec9+=bi('Протокол 6a8c006 опубликован до доступа к R13/R14. Сетка 10 индексов: это отдельный дизайн, не плотные диапазоны IPD-08. Все семь ridge и пять контрольных методов показаны без выбора лучшего.','Protocol 6a8c006 published before access to R13/R14. Ten-index grid: a separate design, not IPD-08 dense bands. All seven ridge values and five control methods are shown without best-method selection.')
 for stage,label in [('stage-A','R11/R12 · exploratory'),('stage-B','R13/R14 · preregistered replication')]:
  p=ROOT/'results/IPD-09-20261203'/stage
  if not (p/'contrasts.json').exists():continue
  rr=json.load(open(p/'contrasts.json'));sec9+=f'<h3>{label}</h3>'+table(rr)
  canonical=[r for r in rr if r['method']=='ridge_0.01']
  passed=sum(r[k]>0 for r in rr for k in ('weak_minus_middle','strong_minus_middle'))
  sec9+=bi(f'Основная модель: {sum(r[k]>0 for r in canonical for k in ("weak_minus_middle","strong_minus_middle"))}/4. Все методы: {passed}/48; общий критерий устойчивости FAIL. При ridge=10⁻⁶ сильный−средний контраст отрицателен на R11 (этап A) и R13 (этап B).',f'Canonical model: {sum(r[k]>0 for r in canonical for k in ("weak_minus_middle","strong_minus_middle"))}/4. All methods: {passed}/48; overall robustness criterion FAIL. At ridge=10⁻⁶ strong−middle is negative on R11 (Stage A) and R13 (Stage B).')
  metrics=list(csv.DictReader((p/'metrics.csv').open()))
  for n in dict.fromkeys(r['network'] for r in metrics):
   selected=[r for r in metrics if r['network']==n and r['method'] in ('ridge_0','ridge_1e-06','ridge_0.01','ridge_1','spearman','partial_ledoit_wolf')]
   sec9+=f'<h3>{n} · selected curves (all methods in table)</h3>'+chart(selected,n+' IPD-09 fixed grid')
  dg=json.load(open(p/'diagnostics.json'));vv=json.load(open(p/'numerical-verification.json'));lo=min(r['condition'] for r in dg if r['ridge']==0);hi=max(r['condition'] for r in dg if r['ridge']==0)
  sec9+=bi(f'Без регуляризации cond(G): {lo:.3g}–{hi:.3g}. Максимальное расхождение SVD/Gram по прогнозу: {max(r["svd_max_prediction_difference"] for r in vv):.3g}. Это численная сверка, не независимый физический эксперимент.',f'Unregularized cond(G): {lo:.3g}–{hi:.3g}. Maximum SVD/Gram prediction difference: {max(r["svd_max_prediction_difference"] for r in vv):.3g}. Numerical cross-check, not an independent physical experiment.')
 sec9+=bi('Отрицательные результаты: устойчивость ко всем регуляризациям и методам проверяется отдельно от основного критерия. Корреляция обусловленности с D описательная и не доказывает механизм. Порядок столбцов и меток узлов остаётся допущением; таблица соответствия в проверенном тексте не найдена.','Negative results: robustness across every regularization and method is separate from the primary criterion. Condition–D correlation is descriptive and does not prove a mechanism. Column-to-node ordering remains assumed; no explicit mapping table was found in the inspected text.','div','boundary')
 sec9+='<p>'+link('experiments/IPD-09/PROTOCOL.md','Protocol')+' · '+link('experiments/IPD-09/RESULT.md','Results and limitations')+' · '+link('experiments/IPD-09/CHANNEL-MAPPING.md','Source mapping audit')+'</p></section>'
 v12=insert(v11,sec9).replace('Research reader / v0.11-reconstructed · 2026-12-02','Research reader / v0.12 · 2026-12-03').replace('IPD-01–08 · v0.11-reconstructed','IPD-01–09 · v0.12')
 v12=v12.replace('</nav>','<a href="#ipd09" data-ru="20 Обусловленность" data-en="20 Conditioning">20 Обусловленность</a></nav>').replace('Φ · TMI / IPD-01</span>','Φ · TMI / IPD-01–09</span>')
 (ROOT/'reader/index.html').write_text(v12)
if __name__=='__main__':main()
