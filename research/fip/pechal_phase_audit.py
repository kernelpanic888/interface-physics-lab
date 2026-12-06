"""Published-figure audit, not access to raw experimental records."""
import hashlib,itertools,json,math
from pathlib import Path
import pymupdf
ROOT=Path(__file__).parent
PDF=ROOT/'sources/pechal2012/1109.1157v2.pdf'
ARCH=ROOT/'sources/pechal2012/arxiv-source.tar.gz'
SHA='e1f5ed1ef32d01b6fcde4c03cb827f379fbccc53c7c9f3461e4f493880bc2372'
assert hashlib.sha256(PDF.read_bytes()).hexdigest()==SHA
def fit0(data):return sum(x*y for x,y in data)/sum(x*x for x,y in data)
def fit(data):
    x=sum(x for x,y in data)/len(data); y=sum(y for x,y in data)/len(data)
    k=sum((a-x)*(b-y) for a,b in data)/sum((a-x)**2 for a,b in data)
    return k,y-k*x
def rmse(data,k):return math.sqrt(sum((y-k*x)**2 for x,y in data)/len(data))
def run():
    doc=pymupdf.open(PDF);p=doc[2]
    # Figure 3(c): coordinates measured in PDF points, not a screenshot.
    # Marker glyphs are Mathematica text elements, separate from fitted curves.
    marks={'cw':[],'ccw':[]}
    for block in p.get_text('dict')['blocks']:
        for line in block.get('lines',[]):
            for span in line['spans']:
                x,y=span['origin']
                if 355<x<430 and 245<y<315 and span['font']=='Mathematica3':
                    if span['text'] in ('æ','à'):
                        key={'æ':'ccw','à':'cw'}[span['text']]
                        marks[key].append((x,y))
    for key in marks:
        marks[key].sort();assert len(marks[key])==10
    # Find ticks from black vector line elements, not text bounding boxes.
    xt=[];yt=[]
    for item in p.get_drawings():
        r=item['rect']
        if 349<r.x0<351 and 245<r.y0<247 and 418<r.x1<420 and 317<r.y1<319:
            for code,a,b in item['items']:
                if code!='l':continue
                if abs(a.y-b.y)<1e-5:yt.append(a.y)
                if abs(a.x-b.x)<1e-5:xt.append(a.x)
    xt.sort();yt.sort();assert len(xt)==3 and len(yt)==5
    sx=(xt[-1]-xt[0])/(math.pi/4);sy=(yt[-1]-yt[0])/(2*math.pi)
    # Glyph-center offset approximated from independently rendered page.
    # Vary each component by ±0.5 PDF point in sensitivity analysis.
    offsets={'cw':(1.9,-1.65),'ccw':(2.02,-1.65)}
    def points(key,dx,dy):
        return [((x+dx-xt[0])/sx,(yt[2]-y-dy)/sy) for x,y in marks[key]]
    cw=points('cw',*offsets['cw']);ccw=points('ccw',*offsets['ccw'])
    def score(cw,ccw):
        k=fit0(cw)
        return {'cw_slope':k,'ccw_slope':fit0(ccw),
                'cw_slope_free_intercept':fit(cw)[0], 'ccw_slope_free_intercept':fit(ccw)[0],
                'cw_intercept':fit(cw)[1],'ccw_intercept':fit(ccw)[1],
                'ccw_rmse_signed':rmse(ccw,-k),'ccw_rmse_unsigned':rmse(ccw,k),
                'ccw_rmse_endpoint_zero':rmse(ccw,0),
                'cw_rmse_theory_2':rmse(cw,2),'ccw_rmse_theory_minus_2':rmse(ccw,-2)}
    nominal=score(cw,ccw)
    sensitivity=[]
    for a,b,c,d in itertools.product((-.5,0,.5),repeat=4):
        r=score(points('cw',offsets['cw'][0]+a,offsets['cw'][1]+b),
                points('ccw',offsets['ccw'][0]+c,offsets['ccw'][1]+d))
        assert r['ccw_rmse_signed']<min(r['ccw_rmse_unsigned'],r['ccw_rmse_endpoint_zero'])
        sensitivity.append(r)
    ranges={key:[min(r[key] for r in sensitivity),max(r[key] for r in sensitivity)] for key in nominal}
    # Independent approximate screen-coordinate transcription, rendered 240 dpi.
    px=[1200,1225,1250,1275,1299,1324,1348,1373,1397,1422]
    py_cw=[933,925,911,903,899,886,873,866,861,840]
    py_ccw=[937,945,954,959,960,985,990,997,1006,1008]
    def raster(ys):return [((x-1192)/((1396-1192)/(math.pi/4)),(934-y)/((1050-819)/(2*math.pi))) for x,y in zip(px,ys)]
    rcw,rccw=raster(py_cw),raster(py_ccw)
    raster_score=score(rcw,rccw)
    assert abs(raster_score['cw_slope']-nominal['cw_slope'])<.05
    assert abs(raster_score['ccw_slope']-nominal['ccw_slope'])<.05
    # Printed adiabatic extrapolation ratios vs independently calculated geometry.
    shapes=[('semicircle',.493,.016,.5),('square',.647,.016,2/math.pi),('figure_eight',0,.07,0)]
    shape_records=[dict(shape=k,reported_ratio=y,reported_uncertainty=u,signed_area_prediction=g,
                        residual=y-g,residual_in_reported_uncertainty=(y-g)/u,
                        endpoint_same_as_circle_residual=y-1) for k,y,u,g in shapes]
    return {'schema':1,'source_sha256':SHA,'source_archive_sha256':hashlib.sha256(ARCH.read_bytes()).hexdigest(),
            'figure':'3(c), PDF page 3','pymupdf':pymupdf.VersionBind,
            'ticks_pdf_points':{'x':xt,'y':yt},'glyph_origins':marks,'center_offsets':offsets,
            'vector_digitized':{'cw':cw,'ccw':ccw},'one_orientation_calibration':nominal,
            '81_offset_sensitivity_ranges':ranges,'raster_crosscheck':raster_score,'shape_ratios':shape_records}
if __name__=='__main__':print(json.dumps(run(),indent=2))
