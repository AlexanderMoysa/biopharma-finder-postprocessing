/* Plotly post_script: actual rotated SVG bounds, peak priority, bounded local search. */
(function () {
  'use strict';
  const gd = document.getElementById('{plot_id}');
  const settings = gd.layout.meta.adaptive_peak_labels;
  const baseShapes = (gd.layout.shapes || []).slice(0, settings.base_shape_count);
  const baseAnnotations = (gd.layout.annotations || []).slice(0, settings.base_annotation_count);
  const status = document.getElementById('bpf-status');
  const root = document.getElementById('bpf-root');
  const font = {size: settings.font_size, color: '#202020', family: 'DejaVu Sans, Arial, sans-serif'};
  const measured = new Map();
  const candidates = [];
  for (let dx = -settings.max_dx; dx <= settings.max_dx; dx++)
    for (let dy = 0; dy <= settings.max_dy; dy++) candidates.push([dx,dy]);
  candidates.sort((a,b) => a[0]*a[0]+a[1]*a[1]-b[0]*b[0]-b[1]*b[1] || Math.abs(a[0])-Math.abs(b[0]) || a[1]-b[1] || a[0]-b[0]);
  const gap = settings.gap;
  const annotation = (text, x, y, extra={}) => ({text,x,y,xref:'x',yref:'y',showarrow:false,
    xanchor:'center',yanchor:'bottom',textangle:-90,font,align:'left',borderpad:0,borderwidth:0,...extra});
  const axes = () => ({x:gd._fullLayout.xaxis, y:gd._fullLayout.yaxis});
  const overlap = (a,b) => a[0]<b[2]+gap && a[2]+gap>b[0] && a[1]<b[3]+gap && a[3]+gap>b[1];
  const cross = (a,b,c) => (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
  const on = (a,b,c) => Math.min(a[0],b[0])-1e-7<=c[0] && c[0]<=Math.max(a[0],b[0])+1e-7 && Math.min(a[1],b[1])-1e-7<=c[1] && c[1]<=Math.max(a[1],b[1])+1e-7;
  function intersects([a,b],[c,d]) {
    const u=cross(a,b,c),v=cross(a,b,d),w=cross(c,d,a),z=cross(c,d,b);
    return (u*v<0 && w*z<0) || [[u,a,b,c],[v,a,b,d],[w,c,d,a],[z,c,d,b]].some(([k,p,q,r])=>Math.abs(k)<1e-7&&on(p,q,r));
  }
  const inside = (p,b) => b[0]<=p[0] && p[0]<=b[2] && b[1]<=p[1] && p[1]<=b[3];
  function lineBox(line,b) {
    const pts=[[b[0],b[1]],[b[2],b[1]],[b[2],b[3]],[b[0],b[3]]];
    return line.some(p=>inside(p,b)) || pts.some((p,i)=>intersects(line,[p,pts[(i+1)%4]]));
  }
  function visible() {
    const {x,y}=axes();
    return settings.peaks.filter(p=>x.l2p(p.rt)>=0 && x.l2p(p.rt)<=x._length && y.l2p(p.y)>=0 && y.l2p(p.y)<=y._length);
  }
  async function measure(peaks) {
    const texts=[...new Set(peaks.flatMap(p=>p.variants))].filter(t=>!measured.has(t));
    if (!texts.length) return;
    // Use real Plotly-rendered, rotated SVG annotations. Invisible probes share
    // a paper-coordinate anchor, not an analytical peak. They are then removed.
    const probes=texts.map(t=>annotation(t,.5,.5,{xref:'paper',yref:'paper',opacity:0}));
    await Plotly.relayout(gd,{annotations:baseAnnotations.concat(probes)});
    const {x,y}=axes(), bounds=gd.getBoundingClientRect();
    const ax=bounds.left+x._offset+x._length/2, ay=bounds.top+y._offset+y._length/2;
    for(let i=0;i<texts.length;i++) {
      const node=gd.querySelector(`.annotation[data-index="${baseAnnotations.length+i}"] .annotation-text-g`);
      if(!node) continue;
      const b=node.getBoundingClientRect();
      if(b.width>0 && b.height>0) measured.set(texts[i],{w:b.width,h:b.height,center:(b.left+b.right)/2-ax,bottom:b.bottom-ay});
    }
  }
  // Use visible primary-axis UV line data. Plotly's full data contains decoded
  // arrays even when the input figure uses binary typed-array serialization.
  function traceEnvelope(x,y) {
    const top=new Float64Array(Math.ceil(x._length)+2).fill(Infinity);
    function record(i,p) { if(i>=0 && i<top.length && Number.isFinite(p)) top[i]=Math.min(top[i],p); }
    for(const t of gd._fullData) {
      if(t.visible!==true || (t.yaxis||'y')!=='y' || !(t.mode||'').includes('lines') || !t.x || !t.y) continue;
      let prev=null;
      for(let i=0;i<Math.min(t.x.length,t.y.length);i++) {
        if(t.x[i]==null || t.y[i]==null || !Number.isFinite(+t.x[i]) || !Number.isFinite(+t.y[i])) {prev=null;continue;}
        const a=x.l2p(+t.x[i]), b=y.l2p(+t.y[i]);
        if(!Number.isFinite(a)||!Number.isFinite(b)){prev=null;continue;}
        record(Math.floor(a),b); record(Math.ceil(a),b);
        if(prev) {
          const [c,d]=prev, lo=Math.max(0,Math.floor(Math.min(a,c))), hi=Math.min(top.length-1,Math.ceil(Math.max(a,c)));
          for(let j=lo;j<=hi;j++) {
            // Minimum over the pixel bin for a conservative trace envelope.
            if(a===c) record(j,Math.min(b,d));
            else {const v=k=>d+Math.max(0,Math.min(1,(k-c)/(a-c)))*(b-d);record(j,Math.min(v(j),v(j+1)));}
          }
        }
        prev=[a,b];
      }
    }
    return top;
  }
  function place(peaks) {
    const {x,y}=axes(), width=x._length,height=y._length, envelope=traceEnvelope(x,y);
    const points=peaks.map(p=>[x.l2p(p.rt),y.l2p(p.y)]);
    const placed=[];
    const clearTrace=box=>{
      for(let i=Math.max(0,Math.floor(box[0]));i<=Math.min(envelope.length-1,Math.ceil(box[2]));i++)
        if(envelope[i]<box[3]+1) return false;
      return true;
    };
    for(const p of [...peaks].sort((a,b)=>b.y-a.y||a.rt-b.rt||a.variants[0].localeCompare(b.variants[0]))) {
      const apex=[x.l2p(p.rt),y.l2p(p.y)], base=y.l2p(p.y+settings.offset_mau);
      // Prefer the complete ID, then wrapping, then RT-only. Every variant
      // has independently measured dimensions; no character-count width guess.
      let found=false;
      for(const text of p.variants) {
        const m=measured.get(text); if(!m) continue;
        for(const [dx,dy] of candidates) {
          const center=apex[0]+dx, bottom=base-dy;
          const box=[center-m.w/2-1,bottom-m.h-1,center+m.w/2+1,bottom+1];
          if(box[0]<0 || box[1]<0 || box[2]>width || box[3]>height || !clearTrace(box)) continue;
          if(placed.some(q=>overlap(box,q.box)||(q.leader&&lineBox(q.leader,box))) || points.some(pt=>inside(pt,box))) continue;
          const leader=dx||dy ? [apex,[center,bottom]] : null;
          if(leader && (placed.some(q=>lineBox(leader,q.box)||(q.leader&&intersects(leader,q.leader))) || points.some(pt=>(pt[0]!==apex[0]||pt[1]!==apex[1])&&intersects(leader,[pt,pt])))) continue;
          placed.push({p,text,m,dx,dy,box,leader,center,bottom,compact:text===p.compact_text&&text!==p.variants[0]});found=true;break;
        }
        if(found) break;
      }
    }
    return placed;
  }
  let busy=false, pending=false, frame=0;
  async function render() {
    if(gd.clientWidth<80 || gd.clientHeight<80)return;
    const peaks=visible();
    await measure(peaks);
    const {x,y}=axes(), placed=place(visible());
    const ann=placed.map(q=>annotation(q.text,q.p.rt,q.p.y+settings.offset_mau,{
      xshift:q.dx-q.m.center,yshift:q.dy+q.m.bottom,hovertext:q.p.variants[0]}));
    const lines=placed.filter(q=>q.leader).map(q=>({type:'line',xref:'x',yref:'y',x0:q.p.rt,y0:q.p.y,
      x1:x.p2l(q.center),y1:y.p2l(q.bottom),line:{color:'#777777',width:.8},layer:'above'}));
    await Plotly.relayout(gd,{annotations:baseAnnotations.concat(ann),shapes:baseShapes.concat(lines)});
    const compact=placed.filter(q=>q.compact).length, omitted=visible().length-placed.length;
    // Expose display-only diagnostic data for regression tests.
    gd._bpfPeakLayout={width:x._length,height:y._length,visible:placed.length,compact,omitted,
      positions:placed.map(q=>({rt:q.p.rt,y:q.p.y,dx:q.dx,dy:q.dy,box:q.box,leader:q.leader,text:q.text}))};
    if(status) status.textContent=`${placed.length} labels · ${compact} RT-only · ${omitted} omitted in crowded view`;
  }
  function schedule() {
    pending=true;
    if(busy||frame) return;
    frame=requestAnimationFrame(async()=>{
      frame=0;busy=true;
      try {while(pending){pending=false;await render();}}
      catch(err){if(status)status.textContent='Adaptive labels unavailable. Use native Plotly view or reopen the chart.';console.error('BPF label layout',err);}
      finally{busy=false;if(pending)schedule();}
    });
  }
  gd.on('plotly_relayout', changes=>{
    if(Object.keys(changes||{}).some(k=>/^(xaxis|yaxis)(\.|$)|^(autosize|width|height)$/.test(k)))schedule();
  });
  gd.on('plotly_restyle',schedule);
  let lastWidth=gd.clientWidth,lastHeight=gd.clientHeight;
  const observer=new ResizeObserver(()=>{
    if(gd.clientWidth===lastWidth&&gd.clientHeight===lastHeight)return;
    lastWidth=gd.clientWidth;lastHeight=gd.clientHeight;
    Plotly.Plots.resize(gd).then(schedule).catch(schedule);
  });
  observer.observe(gd);
  const button=document.getElementById('bpf-fullscreen');
  if(button)button.addEventListener('click',async()=>{
    try{if(document.fullscreenElement)await document.exitFullscreen();else await root.requestFullscreen();}
    catch(e){if(status)status.textContent='Fullscreen blocked by host; use native Plotly view or open the exported HTML in a browser.';}
  });
  document.addEventListener('fullscreenchange',()=>{if(button)button.textContent=document.fullscreenElement?'Exit fullscreen':'Fullscreen';Plotly.Plots.resize(gd).then(schedule).catch(schedule);});
  if(document.fonts) document.fonts.ready.then(schedule); else schedule();
})();
