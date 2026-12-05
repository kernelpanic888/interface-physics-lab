"""Append cumulative IPD-148–166 evidence and keep old checkpoint as historical."""
from pathlib import Path
import csv,html,statistics,re
root=Path(__file__).resolve().parents[1]
prefix='https://github.com/kernelpanic888/interface-physics-lab/blob/main/'
d=list(csv.DictReader((root/'results/IPD-156-homogeneous-strong/comparison.csv').open()))
m=list(csv.DictReader((root/'results/IPD-165-antipodal/metrics.csv').open()))
assert len(d)==36 and len(m)==474
def mean(a,key):return statistics.mean(float(x[key]) for x in a)
def points(mode):return [mean([x for x in d if x['mode']==mode],f'D{i}') for i in (5,20,95)]
for lang,name in [('ru','index.html'),('en','en.html')]:
 f=root/'reader'/name;s=f.read_text()
 assert 'id="ipd166-checkpoint"' not in s
 def bi(tag,ru,en,attrs=''):
  return f'<{tag} {attrs} data-ru="{html.escape(ru,quote=True)}" data-en="{html.escape(en,quote=True)}">{html.escape(ru if lang=="ru" else en)}</{tag}>'
 # Preserve prior historical section; replace only first-screen checkpoint teaser.
 intro=bi('p','Теперь мы видим, что происходит в сигналах: на основной частоте генераторы уже двигаются почти вместе, а на половинной частоте распадаются на две группы с противоположными фазами. В среднем режиме знакомые соединения становятся труднее отличить от непрямых. Такое состояние обнаружено и в аналоговых, и в гибридных записях.','We can now see what happens in the signals: the oscillators move nearly together at the main frequency, while at half the frequency they form two groups with opposite phases. In the intermediate regime, known direct connections become harder to distinguish from indirect alternatives. This state appears in both analog and hybrid recordings.')
 intro+=bi('p','В компьютерной модели важны история усиления взаимодействия и скорость восстановления нелинейной части генератора. Модель повторила характерную форму провала, но реальный параметр аппаратуры ещё не измерен.','In the computer model, the history of increasing coupling and the nonlinear part of each oscillator’s relaxation rate matter. The model reproduced the characteristic dip, but the actual hardware parameter has not been measured.')
 intro+=bi('a','Новый результат и главный график','New result and main graph','href="#ipd166-checkpoint"')
 pattern=r'<p [^>]*data-ru="Новый результат: на компьютере.*?</a>'
 assert len(re.findall(pattern,s,flags=re.S))==1
 s=re.sub(pattern,lambda _:intro,s,flags=re.S)
 h='<section id="ipd166-checkpoint"><div class="tag">IPD-148–166 · research checkpoint</div>'
 h+=bi('h2','Две частоты — два способа согласовать движение','Two frequencies, two ways to coordinate')
 h+=bi('p','Основная частота (~1164 Гц в исходных записях) почти согласована между генераторами. На половинной частоте (~582 Гц) образуются две противоположные фазовые группы. В исходных данных первый момент в среднем режиме 0,101, второй — 0,788. Это не просто случайные фазы.','At the main frequency (~1164 Hz in the original recordings), oscillators become nearly aligned. At half the frequency (~582 Hz), two opposite phase groups form. The intermediate first moment is 0.101 and second moment 0.788 in the original recordings. This is not merely random phase.')
 # Simple illustrative SVG: primary phase coherent, antipodal half groups; no topology implied.
 h+='<svg viewBox="0 0 760 200" role="img" aria-label="Illustrative main and half-frequency phase groups" style="width:100%;height:auto;max-width:760px;background:#0b1b15;border:1px solid #315247">'
 for x,ru,en in [(190,'Основная частота','Main frequency'),(570,'Половинная частота','Half frequency')]:
  h+=bi('text',ru,en,f'x="{x}" y="24" text-anchor="middle" fill="#d8e9df" font-size="17"')
  h+=f'<circle cx="{x}" cy="102" r="58" fill="none" stroke="#537a66" stroke-width="1.5"/><line x1="{x-60}" x2="{x+60}" y1="102" y2="102" stroke="#29483b"/>'
 for x,angle,color in [(190,-.15,'#72f5a4'),(190,.03,'#72f5a4'),(190,.15,'#72f5a4'),(570,-.15,'#72f5a4'),(570,.15,'#72f5a4'),(570,3.02,'#ff8a96'),(570,3.29,'#ff8a96')]:
  import math
  h+=f'<circle cx="{x+58*math.cos(angle):.2f}" cy="{102+58*math.sin(angle):.2f}" r="6" fill="{color}"/>'
 h+=bi('text','Условная схема фаз, не граф физических соединений','Illustrative phase diagram, not the physical connection graph','x="380" y="188" text-anchor="middle" fill="#b8cfc1" font-size="15"')+'</svg>'
 h+=bi('h3','Главный график: реальная запись и модель','Main chart: recordings and model')
 h+=bi('p','Девять общих конфигураций R12–R20. Параметры модели выбраны только по записям без взаимодействия, до проверки сопряжённых сигналов. По обеим кривым средняя точка хуже краёв.','Nine common layouts R12–R20. Model parameters were selected solely from zero-coupling records, before testing coupled signals. In both curves the middle point is below the endpoints.')
 h+='<svg viewBox="0 0 760 360" role="img" aria-label="D distinguishability at three measured anchors" style="width:100%;height:auto;max-width:760px;background:#0b1b15;border:1px solid #315247">'
 X=lambda i:78+(i-5)/90*620;Y=lambda v:285-(v-.4)/.45*230
 for tick in (.4,.5,.6,.7,.8):
  y=Y(tick);h+=f'<line x1="78" x2="698" y1="{y:.1f}" y2="{y:.1f}" stroke="#29483b"/><text x="65" y="{y+5:.1f}" text-anchor="end" fill="#d8e9df" font-size="14">{tick:.1f}</text>'
 for i in (5,20,95):
  x=X(i);h+=f'<line x1="{x:.1f}" x2="{x:.1f}" y1="55" y2="285" stroke="#29483b"/><text x="{x:.1f}" y="308" text-anchor="middle" fill="#d8e9df" font-size="14">{i}</text>'
 for mode,color,label,eng,sty in [('measured','#72f5a4','Реальные записи','Recorded data',''),('homogeneous','#7ab9ff','Модель, калиброванная при нуле','Zero-calibrated model',' stroke-dasharray="6 5"')]:
  ps=points(mode);p=' '.join(f'{X(i):.1f},{Y(v):.1f}' for i,v in zip((5,20,95),ps))
  h+=f'<polyline points="{p}" fill="none" stroke="{color}" stroke-width="3"{sty}/>'
  for i,v in zip((5,20,95),ps): h+=f'<circle cx="{X(i):.1f}" cy="{Y(v):.1f}" r="5" fill="{color}"/>'
  h+=bi('text',label,eng,f'x="285" y="{22 if mode=="measured" else 44}" fill="{color}" font-size="15"')
 h+=bi('text','D — различимость (выше лучше)','D — distinguishability (higher is better)','x="12" y="23" fill="#d8e9df" font-size="14"')
 h+=bi('text','Индекс взаимодействия · линии только соединяют измеренные точки','Coupling index · lines only connect measured points','x="380" y="342" text-anchor="middle" fill="#b8cfc1" font-size="14"')+'</svg>'
 h+='<div style="overflow-x:auto"><table><thead><tr>'+bi('th','Режим','Mode')+''.join(f'<th>{i}</th>' for i in (5,20,95))+bi('th','Совместный критерий','Joint criterion')+'</tr></thead><tbody>'
 for mode,ru,en in [('measured','Записи','Recorded data'),('ascending','Предыдущая модель','Previous model'),('calibrated','Индивидуальная калибровка','Node-specific calibration'),('homogeneous','Общая калибровка','Pooled calibration')]:
  a=[x for x in d if x['mode']==mode];h+='<tr>'+bi('td',ru,en)+''.join(f'<td>{v:.3f}</td>' for v in points(mode))+f'<td>{sum(int(x["joint"]) for x in a)}/9</td></tr>'
 h+='</tbody></table></div>'
 h+=bi('h3','Проверки на других записях и аппаратах','Checks on other recordings and implementations')
 h+=bi('p','IPD-162: две внешние аналоговые сети воспроизвели контраст между сопоставимым промежуточным и сильным состоянием; одна сеть не имеет листовых узлов. Слабое состояние не удалось сопоставить. IPD-165: на обеих гибридных конфигурациях подтверждены две противоположные фазовые группы. Точная матрица гибридных соединений отсутствует, поэтому D там не вычислялся.','IPD-162: two external analog layouts reproduced the matched intermediate-to-strong contrast; one has no leaf nodes. Weak-state matching was unavailable. IPD-165: two opposite phase groups also appear in both hybrid layouts. Their exact adjacency matrices are unavailable, so D was not computed there.')
 h+=bi('p','Отрицательная проверка IPD-166: в сети SW устранение энергии высоких графовых мод не восстановило D в среднем режиме, хотя фазовый показатель улучшился. Это исключает простое объяснение одной величиной.','Negative IPD-166 control: removing high graph-mode energy in SW did not restore middle D even though the signed phase margin improved. A single scalar explanation is insufficient.')
 h+=bi('div','Граница утверждения: сигнал и модельный механизм подтверждены разными проверками, но физическая причина именно реальной установки не установлена. Не измерены действительные параметры элементов и эффективное сопряжение, не удостоверено соответствие каналов узлам, нет реального управляемого сравнения истории. Нового универсального физического закона не заявляем.','Claim boundary: the signal pattern and candidate model mechanism have multiple checks, but the actual apparatus cause is not established. Actual component parameters, effective coupling, channel-to-node correspondence and real controlled history comparison are missing. No new universal physical law.','class="boundary"')
 h+='<p>'+ ' · '.join(f'<a href="{prefix}experiments/IPD-{n}/RESULT.md">IPD-{n}</a>' for n in range(148,167))+'</p></section>'
 marker='<section id="sources"'
 assert s.count(marker)==1;s=s.replace(marker,h+marker)
 s=s.replace('Research reader / IPD-147 checkpoint · 2026-12-05','Research reader / IPD-166 checkpoint · 2026-12-05')
 s=s.replace('IPD-148/149 выполняют дополнительные проверки.','IPD-148/149 — последующие проверки; см. новый раздел.').replace('IPD-148/149 are additional checks.','IPD-148/149 are subsequent checks; see the newer section.')
 s=s.replace('</nav>',bi('a','Две фазовые группы','Two phase groups','href="#ipd166-checkpoint"')+'</nav>')
 f.write_text(s)
