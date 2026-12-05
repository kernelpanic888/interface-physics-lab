"""Append an evidence checkpoint to both cumulative readers, preserving earlier sections."""
from pathlib import Path
import csv,html,statistics
root=Path(__file__).resolve().parents[1]
prefix='https://github.com/kernelpanic888/interface-physics-lab/blob/main/'
rows=list(csv.DictReader((root/'results/IPD-147-history-transfer/comparison.csv').open()))
def mean(mode,key):return statistics.mean(float(x[key]) for x in rows if x['mode']==mode)
def count(mode):return sum(float(x['half_margin20'])<0 and float(x['D20'])<float(x['D5']) for x in rows if x['mode']==mode)
assert all(len([x for x in rows if x['mode']==m])==18 for m in ('measured','independent','ascending'))
for lang,name in [('ru','index.html'),('en','en.html')]:
 f=root/'reader'/name;s=f.read_text()
 assert 'id="ipd147-checkpoint"' not in s
 def bi(tag,ru,en,attrs=''):
  return f'<{tag} {attrs} data-ru="{html.escape(ru,quote=True)}" data-en="{html.escape(en,quote=True)}">{html.escape(ru if lang=="ru" else en)}</{tag}>'
 intro=bi('p','Новый результат: на компьютере мы повторили опыт, постепенно усиливая взаимодействие. В 17 из 18 сетей это вернуло одновременно ухудшение распознавания и характерное изменение фаз. При отдельных запусках получилось только в одной. Возможно, важно не только насколько сильно устройства связаны, но и как они пришли к этому состоянию.','New result: in a computer simulation, gradually increasing coupling restored both reduced detectability and the characteristic phase change in 17 of 18 layouts, versus one with separate starts. How the devices reached a state may matter as much as coupling strength.')
 intro+=bi('a','Новая проверка: история колебаний →','New test: oscillation history →','href="#ipd147-checkpoint"')
 marker='          <div\n            class="boundary"\n            data-ru="Итак:'
 assert s.count(marker)==1
 s=s.replace(marker,intro+'\n'+marker)
 h='<section id="ipd147-checkpoint"><div class="tag">IPD-145–147 · research checkpoint</div>'
 h+=bi('h2','Один и тот же режим, разная история','Same coupling, different history')
 h+=bi('p','На реальных записях сравниваются известные прямые соединения и локальные альтернативы. Отрицательная разность косинусов фаз в полосе около половины основной частоты означает, что прямые соединения в этой метрике менее согласованы.','Direct connections are compared with local alternatives in real recordings. A negative difference in phase cosines near half the dominant frequency means direct connections are less aligned by this metric.')
 h+=bi('p','IPD-146: при одинаковом коэффициенте .06 и одинаковых параметрах модели разные пути к режиму оставляли разные фазовые состояния на протяжении 10 секунд. В IPD-147 постепенное усиление восстановило отрицательный средний показатель на 17 из 18 проверочных конфигураций.','IPD-146: at identical coupling .06 and model parameters, different histories retained different phase states for 10 seconds. In IPD-147 an ascending ramp restored the negative mean margin in 17 of 18 transfer layouts.')
 h+='<svg viewBox="0 0 760 310" role="img" aria-label="IPD-147 signed mean half-band graph margin" style="width:100%;height:auto;max-width:760px;background:#0b1b15;border:1px solid #315247">'
 h+='<line x1="400" x2="400" y1="40" y2="248" stroke="#c8d9ce" stroke-dasharray="5 5"/>'
 for j,(m,ru,en,color) in enumerate([('measured','Реальные записи','Recorded data','#72f5a4'),('independent','Отдельные запуски','Separate starts','#fd8793'),('ascending','Постепенное усиление','Ascending ramp','#7ab9ff')]):
  v=mean(m,'half_margin20');y=63+78*j;x=400+v*900
  h+=bi('text',ru,en,f'x="20" y="{y-7}" fill="#d8e9df" font-size="15"')
  h+=f'<rect x="{min(x,400):.2f}" y="{y}" width="{abs(x-400):.2f}" height="24" fill="{color}" rx="3"/>'
  h+=f'<text x="{x-8 if v<0 else x+8:.2f}" y="{y+18}" text-anchor="{"end" if v<0 else "start"}" font-size="17" fill="{color}">{v:+.3f}</text>'
 h+=bi('text','Средняя знаковая фазовая разность · 18 конфигураций','Mean signed phase margin · 18 layouts','x="20" y="290" fill="#b8cfc1" font-size="14"')+'</svg>'
 h+='<div style="overflow-x:auto"><table><thead><tr>'+bi('th','Режим','Mode')+bi('th','D при 5','D at 5')+bi('th','D при 20','D at 20')+bi('th','Совпало','Joint match')+'</tr></thead><tbody>'
 for m,ru,en in [('measured','Записи','Recorded data'),('independent','Отдельные запуски','Separate starts'),('ascending','Постепенное усиление','Ascending ramp')]:
  h+='<tr>'+bi('td',ru,en)+f'<td>{mean(m,"D5"):.3f}</td><td>{mean(m,"D20"):.3f}</td><td>{count(m)}/18</td></tr>'
 h+='</tbody></table></div>'
 h+=bi('div','Граница вывода: здесь проверены слабый и средний режимы, не весь провал. Модель слишком сильно противопоставляет фазу у листовых узлов, коэффициент .30 не измерен на аппаратуре, соответствие каналов и узлов не удостоверено. История — проверяемая гипотеза, а не установленная физическая причина. IPD-148/149 выполняют дополнительные проверки.','Claim boundary: weak and intermediate anchors have been tested, not the full dip. The model overstates leaf phase opposition, the .30 gain is not calibrated on hardware, and channel-to-node mapping is unverified. History is a testable hypothesis, not an established physical cause. IPD-148/149 are additional checks.','class="boundary"')
 h+='<p>'+ ' · '.join(f'<a href="{prefix}experiments/IPD-{n}/RESULT.md">IPD-{n}</a>' for n in (145,146,147))+'</p>'
 h+=bi('h3','Накопительный журнал IPD-57–147','Cumulative journal IPD-57–147')
 h+=bi('p','Все доступные протоколы и результаты, включая отрицательные. Предыдущие разделы сохранены.','All available protocols and results, including negative findings. Earlier sections are preserved.')
 h+='<div style="display:flex;flex-wrap:wrap;gap:10px">' 
 for n in range(57,148):
  p=root/f'experiments/IPD-{n}/RESULT.md'
  if p.exists():h+=f'<a href="{prefix}experiments/IPD-{n}/RESULT.md">IPD-{n}</a>'
 h+='</div></section>'
 marker='<section id="sources"'
 assert s.count(marker)==1
 s=s.replace(marker,h+marker)
 s=s.replace('Research reader / v0.13 · 2026-12-03','Research reader / IPD-147 checkpoint · 2026-12-05')
 assert s.count('</nav>')==1
 s=s.replace('</nav>',bi('a','История взаимодействия','Interaction history','href="#ipd147-checkpoint"')+'</nav>')
 f.write_text(s)
