"""Self-contained HTML report (design §10.2): one tab per gene list with its key findings, sortable and
filterable tables, an interactive theme network and the figures.

The report needs no network connection: the network viewer is the small script NET_JS below (the node
positions are computed by the figure code, so no layout library is needed), and the only remote file
is the web font, which falls back to the system font.
"""
from __future__ import annotations

import html
import json
import numbers
from pathlib import Path

import numpy as np
import pandas as pd

from ..core.schema import note_level, safe_folder, split_notes
from .findings import key_findings, tool_problems

CSS = """
/* Theme: flat Bootstrap-3 "Flatly" palette — dark slate navbar, teal links, white panels (matches the web app) */
@import url("https://fonts.googleapis.com/css?family=Lato:400,700,400italic&display=swap");
:root{--navy:#2c3e50;--navy-dark:#1a242f;--teal:#18bc9c;--teal-dark:#128f76;--blue:#3498db;--orange:#f39c12;
--red:#e74c3c;--grey:#95a5a6;--grey-2:#b4bcc2;--line:#ecf0f1;--line-2:#dddddd;--bg:#ffffff;--ink:#2c3e50;
--t1:#2c3e50;--t2:#18bc9c;--t3:#95a5a6;--ok:#18bc9c;--warn:#f39c12;--bad:#e74c3c;--surface:#ffffff;--ink-2:#5d6d6e}
*{box-sizing:border-box}html{scroll-padding-top:120px}
body{margin:0;padding-top:60px;background:var(--bg);color:var(--ink);font:15px/1.42857 "Lato","Helvetica Neue",Helvetica,Arial,sans-serif}
a{color:var(--teal-dark);text-decoration:none}a:hover{color:var(--teal-dark);text-decoration:underline}
code{padding:2px 4px;font-size:90%;color:#c7254e;background:#f9f2f4;border-radius:4px}
.navbar{position:fixed;top:0;left:0;right:0;height:60px;background:var(--navy);z-index:1030}
.navbar .container{display:flex;align-items:center;height:60px}
.navbar-brand{color:#fff;font-size:19px;padding:0 15px;line-height:60px;white-space:nowrap}
.navbar-brand:hover{color:var(--teal);text-decoration:none}
.navbar-nav{display:flex;margin:0 0 0 auto;padding:0;list-style:none}
.navbar-nav a{display:block;color:#fff;padding:0 15px;line-height:60px;font-size:14px}
.navbar-nav a:hover{background:var(--navy-dark);color:var(--teal);text-decoration:none}
.container{width:100%;max-width:1400px;margin:0 auto;padding:0 15px}
header{padding:24px 0 6px}h1{margin:0 0 10px;font-size:32px;font-weight:400}
.meta{color:var(--ink-2);font-size:13px}
.facts{display:grid;grid-template-columns:repeat(auto-fit,minmax(230px,1fr));gap:4px 24px;margin:0 0 10px;font-size:13px}
.facts div{overflow-wrap:anywhere}.facts b{color:var(--ink-2);font-weight:400;margin-right:6px}
main{padding:0 0 30px}
.tabs{display:flex;gap:2px;flex-wrap:wrap;padding:8px 0;border-bottom:1px solid var(--line);position:sticky;top:60px;
background:var(--bg);z-index:5}
.tabs button{border:0;background:none;color:var(--teal-dark);padding:10px 15px;border-radius:4px;cursor:pointer;font:inherit}
.tabs button:hover{background:var(--line)}.tabs button.active{background:var(--navy);color:#fff}
.q{display:none}.q.active{display:grid;grid-template-columns:210px minmax(0,1fr);gap:0 26px;align-items:start}
/* side bar: links to the result blocks of the list, kept in view while the page scrolls */
.side{position:sticky;top:128px;max-height:calc(100vh - 148px);overflow:auto;margin-top:28px;padding:2px 0 8px;font-size:13.5px;
border-right:1px solid var(--line)}
.side b{display:block;font-size:11.5px;font-weight:700;letter-spacing:.06em;text-transform:uppercase;color:var(--ink-2);
padding:4px 12px 6px}
.side a{display:block;padding:5px 12px;border-left:3px solid transparent;color:var(--ink);line-height:1.3;overflow-wrap:anywhere}
.side a.sub{padding:3px 12px 3px 26px;font-size:12.5px;color:var(--ink-2)}
.side a:hover{background:var(--line);text-decoration:none}
.side a.on{border-left-color:var(--teal);color:var(--teal-dark);font-weight:700;background:#f4f8f7}
.qbody{min-width:0}.qbody>h2:first-child{margin-top:28px}
h2{font-size:19px;font-weight:400;background:var(--line);color:var(--navy);padding:10px 15px;border-radius:4px;margin:28px 0 10px}
h3{font-size:17px;font-weight:400;margin:20px 0 6px;color:var(--navy)}
.cards{display:flex;gap:12px;flex-wrap:wrap;margin:14px 0}.card{background:#fff;border:1px solid var(--line);border-radius:4px;
padding:10px 16px;min-width:150px;box-shadow:0 1px 1px rgba(0,0,0,.05)}.card b{display:block;font-size:26px;font-weight:400;color:var(--navy)}
.card span{color:var(--ink-2);font-size:12px}
.findings{border:1px solid var(--line-2);border-left:4px solid var(--navy);border-radius:4px;padding:10px 16px;margin:12px 0;background:#fff}
.findings h3{margin:0 0 6px}.findings ul{margin:0;padding-left:20px}.findings li{margin:5px 0}
.findings .f-caution{color:#8a4b08}
table{border-collapse:collapse;width:100%;font-size:13px;margin:0}
th,td{padding:8px;line-height:1.42857;border-top:1px solid var(--line);text-align:left;vertical-align:top}
thead th{cursor:pointer;color:var(--navy);border-top:0;border-bottom:2px solid var(--line);position:sticky;top:0;background:#fff;
white-space:nowrap;user-select:none}
thead th::after{content:" ↕";color:var(--grey-2);font-size:11px}
thead th.asc::after{content:" ▲";color:var(--navy)}thead th.desc::after{content:" ▼";color:var(--navy)}
thead th[title]{text-decoration:underline dotted var(--grey-2);text-underline-offset:3px}
tbody tr:nth-child(odd){background:#f9f9f9}tbody tr:hover{background:var(--line)}
td.num{text-align:right;font-variant-numeric:tabular-nums}
.scroll{max-height:560px;overflow:auto;border:1px solid var(--line);border-radius:4px}
.tbar{display:flex;gap:8px;align-items:center;flex-wrap:wrap;margin:10px 0 6px;font-size:13px}
.tbar input[type=search],.netbar input[type=search]{font:inherit;font-size:13px;padding:6px 10px;border:1px solid var(--line-2);
border-radius:4px;min-width:260px}
.tbar button,.netbar button{font:inherit;font-size:12px;padding:5px 10px;border:1px solid var(--line-2);border-radius:4px;
background:#fff;color:var(--ink);cursor:pointer}
.tbar button.on{background:var(--navy);border-color:var(--navy);color:#fff}
.tbar .count{color:var(--ink-2)}
.badge{display:inline-block;padding:2px 7px;border-radius:10px;font-size:11px;font-weight:700;color:#fff;white-space:nowrap}
.b1{background:var(--t1)}.b2{background:#128f76}.b3{background:#6c7a7b}
.st-ok{color:var(--teal-dark);font-weight:700}.st-error,.st-timeout{color:#c0392b;font-weight:700}.st-skipped,.st-empty{color:var(--ink-2)}
.warn,.err{padding:10px 15px;border-radius:4px;color:#fff;margin:8px 0;font-size:14px}
.warn{background:#b9540b}.err{background:#b02a1e}
.warn::before{content:"Warning: ";font-weight:700}.err::before{content:"Error: ";font-weight:700}
details.info{background:#f4f8fb;border-color:#d6e4ee}details.info summary{color:var(--navy)}
details.info ul{margin:6px 0 2px;padding-left:20px;font-size:13.5px}details.info li{margin:4px 0}
img{max-width:100%;height:auto;border:1px solid var(--line);border-radius:4px;background:#fff;display:block}
figure{margin:0}figcaption{display:flex;gap:12px;justify-content:space-between;font-size:12.5px;color:var(--ink-2);margin:4px 2px 0}
figcaption a{white-space:nowrap}
.grid2{display:grid;grid-template-columns:repeat(auto-fit,minmax(460px,1fr));gap:18px 15px;align-items:start}
details{border:1px solid var(--line);border-radius:4px;padding:8px 15px;margin:10px 0;background:#fff}
summary{cursor:pointer;color:var(--teal-dark)}.genes{color:var(--ink-2);font-size:12px}
.netbar{display:flex;gap:10px;align-items:center;flex-wrap:wrap;margin:8px 0;font-size:13px}
.netbar label{display:flex;gap:5px;align-items:center}
.netkey{display:flex;gap:14px;flex-wrap:wrap;font-size:12.5px;color:var(--ink-2);margin:6px 2px 0}
.netkey i{display:inline-block;width:11px;height:11px;border-radius:50%;margin-right:5px;vertical-align:-1px}
.net{border:1px solid var(--line);border-radius:4px;background:#fff;overflow:hidden}
.net svg{display:block;width:100%;max-height:78vh;cursor:grab;touch-action:none}.net svg.drag{cursor:grabbing}
.net line{stroke:#c9d6df}.net line.x{stroke:#e3eaef}.net circle{stroke:#fff;stroke-width:1.5;cursor:pointer}
.net circle.t1{fill:var(--t1)}.net circle.t2{fill:var(--t2)}.net circle.t3{fill:var(--t3)}.net circle.t0{fill:#b8b7b2}
.net circle.sel{stroke:var(--orange);stroke-width:3}
.net text{font-family:inherit;fill:var(--ink);paint-order:stroke;stroke:#fff;stroke-width:3px;stroke-linejoin:round;pointer-events:none}
.net text.tt{font-size:12px;font-weight:700}.net text.nl{font-size:10.5px;display:none}.net text.nl.on,.net.all text.nl{display:block}
.net .dim{opacity:.15}
.tip{position:fixed;pointer-events:none;background:#fff;border:1px solid var(--line-2);border-radius:4px;
padding:8px 10px;font-size:12px;max-width:360px;box-shadow:0 4px 14px rgba(0,0,0,.15);display:none;z-index:20}
.tip b{display:block;font-size:13px;margin-bottom:2px}.tip span{display:block}
.footer-border{margin-top:30px;border-top:1px dashed var(--line-2)}
.footer-copyright{margin:15px 0 30px;line-height:24px;text-align:right;font-size:14px}
@media (max-width:1000px){.q.active{display:block}.side{position:static;max-height:none;border-right:0;border-bottom:1px solid var(--line);display:flex;flex-wrap:wrap;gap:0 4px;margin-top:14px}.side b{width:100%}.side a,.side a.sub{padding:4px 10px;border-left:0}.side a.sub{display:none}}
@media (max-width:600px){.grid2{grid-template-columns:1fr}.navbar-nav a{padding:0 8px;font-size:12px}}
@media print{.navbar,.tabs,.tbar,.netbar,.side{display:none}body{padding-top:0}.q,.q.active{display:block}.scroll{max-height:none}}
"""

# Tables: sort on a header click (numbers as numbers, text as text, empty cells last), filter by text and tier.
TABLE_JS = """
function showTab(i){document.querySelectorAll('.q').forEach((e,j)=>e.classList.toggle('active',i===j));
document.querySelectorAll('.tabs button').forEach((e,j)=>e.classList.toggle('active',i===j));
if(window.spy)spy();}
document.addEventListener('click',e=>{const th=e.target.closest('thead th');if(!th)return;const tb=th.closest('table');
const i=th.cellIndex,asc=!th.classList.contains('asc');
tb.querySelectorAll('thead th').forEach(h=>h.classList.remove('asc','desc'));th.classList.add(asc?'asc':'desc');
const key=r=>{const c=r.cells[i];const v=(c.dataset.v??c.textContent).trim();if(v==='')return null;
const n=Number(v);return isNaN(n)?v.toLowerCase():n};
const rows=[...tb.tBodies[0].rows].map(r=>[key(r),r]);
rows.sort((a,b)=>{const x=a[0],y=b[0];if(x===null||y===null)return (x===null)-(y===null);
const nx=typeof x==='number',ny=typeof y==='number';
if(nx&&ny)return (x-y)*(asc?1:-1);if(nx!==ny)return nx?-1:1;return x.localeCompare(y)*(asc?1:-1)});
rows.forEach(r=>tb.tBodies[0].appendChild(r[1]));});
function filterTable(bar){const box=bar.parentNode,q=bar.querySelector('input').value.trim().toLowerCase();
const tiers=[...bar.querySelectorAll('button.on')].map(b=>b.dataset.tier);
const rows=[...box.querySelectorAll('tbody tr')];let n=0;
rows.forEach(r=>{const ok=(!q||r.textContent.toLowerCase().includes(q))&&(!tiers.length||tiers.includes(r.dataset.tier));
r.style.display=ok?'':'none';n+=ok});
bar.querySelector('.count').textContent=n===rows.length?rows.length+' rows':n+' of '+rows.length+' rows';}
document.addEventListener('input',e=>{const bar=e.target.closest('.tbar');if(bar)filterTable(bar);});
document.addEventListener('click',e=>{const b=e.target.closest('.tbar button');if(!b)return;b.classList.toggle('on');
filterTable(b.closest('.tbar'));});
"""

# Side bar: a link to a folded block opens it; the link of the block in view is marked.
SIDE_JS = """
document.addEventListener('click',e=>{const a=e.target.closest('.side a');if(!a)return;
const t=document.getElementById(a.getAttribute('href').slice(1));if(!t)return;
if(t.tagName==='DETAILS')t.open=true;e.preventDefault();t.scrollIntoView({behavior:'smooth',block:'start'});
history.replaceState(null,'',a.getAttribute('href'));});
let spyWait=false;
function spy(){spyWait=false;const sec=document.querySelector('.q.active');if(!sec)return;
const links=[...sec.querySelectorAll('.side a')];let cur=null;
const edge=(parseFloat(getComputedStyle(document.documentElement).scrollPaddingTop)||120)+12;
links.forEach(a=>{const t=document.getElementById(a.getAttribute('href').slice(1));
if(t&&t.getBoundingClientRect().top<=edge)cur=a;});
if(innerHeight+scrollY>=document.documentElement.scrollHeight-4&&links.length)cur=links[links.length-1];
links.forEach(a=>a.classList.toggle('on',a===(cur||links[0])));
const on=sec.querySelector('.side a.on');
if(on){const s=on.parentNode,r=on.getBoundingClientRect(),b=s.getBoundingClientRect();
if(r.top<b.top||r.bottom>b.bottom)s.scrollTop+=r.top-b.top-b.height/2;}}
addEventListener('scroll',()=>{if(!spyWait){spyWait=true;requestAnimationFrame(spy);}},{passive:true});
addEventListener('resize',spy);
"""

# Theme network: SVG drawn from the positions computed by viz.static.enrichment_map (no layout library).
NET_JS = """
const TIERS={1:'ROBUST',2:'SUPPORTED',3:'SINGLE-TOOL',0:'not significant'},SVG='http://www.w3.org/2000/svg';
function sv(tag,at,parent){const e=document.createElementNS(SVG,tag);for(const k in at)e.setAttribute(k,at[k]);
if(parent)parent.appendChild(e);return e;}
function drawNet(box,data){if(!box||!data||!data.nodes||!data.nodes.length)return;
const wrap=box.closest('.netwrap'),tip=document.getElementById('tip');
const nodes=data.nodes.map(n=>Object.assign({},n.data,n.position)),byId={},groups={};
const rad=n=>4+0.9*Math.sqrt(Math.max(+n.score||0,0));
nodes.forEach(n=>{byId[n.id]=n;n.r=rad(n);n.nb=new Set([n.id]);(groups[n.theme]??=[]).push(n);});
let x0=1e9,x1=-1e9,y0=1e9,y1=-1e9;nodes.forEach(n=>{x0=Math.min(x0,n.x);x1=Math.max(x1,n.x);y0=Math.min(y0,n.y);y1=Math.max(y1,n.y);});
const home=[x0-80,y0-95,x1-x0+300,y1-y0+145];let vb=home.slice();
const svg=sv('svg',{viewBox:vb.join(' '),role:'img','aria-label':'Theme network'},box);
svg.style.aspectRatio=vb[2]+'/'+vb[3];
const gE=sv('g',{},svg),gN=sv('g',{},svg),gT=sv('g',{},svg),gL=sv('g',{},svg);
const edges=(data.edges||[]).map(e=>{const a=byId[e.data.source],b=byId[e.data.target];if(!a||!b)return null;
a.nb.add(b.id);b.nb.add(a.id);
const same=a.theme===b.theme;      // lines between themes are kept thin and pale: they are context
return {a,b,el:sv('line',{x1:a.x,y1:a.y,x2:b.x,y2:b.y,'stroke-width':same?0.6+2.4*e.data.weight:0.7,class:same?'':'x'},gE)};}).filter(Boolean);
const cut=(s,n)=>s.length>n?s.slice(0,n-1)+'…':s;
for(const [name,ns] of Object.entries(groups)){if(ns.length<2)continue;
const cx=ns.reduce((s,n)=>s+n.x,0)/ns.length,top=Math.min(...ns.map(n=>n.y-n.r));
const lines=[];name.split(' ').forEach(w=>{const l=lines.length-1;
if(l>=0&&(lines[l]+' '+w).length<=26)lines[l]+=' '+w;else lines.push(w);});
if(lines.length>3){lines.length=3;lines[2]=cut(lines[2]+' …',26);}
lines.forEach((t,k)=>sv('text',{x:cx,y:top-12-14*(lines.length-1-k),'text-anchor':'middle',class:'tt'},gT).textContent=t);}
nodes.forEach(n=>{n.el=sv('circle',{cx:n.x,cy:n.y,r:n.r,class:'t'+(n.tier||0),tabindex:0},gN);
n.lab=sv('text',{x:n.x+n.r+4,y:n.y+3.5,class:'nl'+(groups[n.theme].length===1?' on':'')},gL);
n.lab.textContent=groups[n.theme].length===1?cut(n.theme,46):cut(n.label,46);
const line=(t,b)=>{const s=document.createElement(b?'b':'span');s.textContent=t;tip.appendChild(s);};
const show=ev=>{tip.textContent='';line(n.label,true);line('Theme: '+n.theme);
line(n.db+' · '+TIERS[n.tier||0]+' · score '+(+n.score).toFixed(1)+' · tools '+n.support+' · adj. P '+(+n.padj).toPrecision(2));
const g=(n.genes||'').split(';').filter(Boolean);line(g.slice(0,25).join(', ')+(g.length>25?' … ('+g.length+' genes)':''));
tip.lastChild.className='genes';tip.style.display='block';
nodes.forEach(m=>m.el.classList.toggle('dim',!n.nb.has(m.id)));edges.forEach(e=>e.el.classList.toggle('dim',e.a!==n&&e.b!==n));};
const hide=()=>{tip.style.display='none';apply();};
n.el.addEventListener('mouseenter',show);n.el.addEventListener('focus',show);
n.el.addEventListener('mouseleave',hide);n.el.addEventListener('blur',hide);
n.el.addEventListener('mousemove',ev=>{tip.style.left=Math.min(ev.clientX+14,innerWidth-380)+'px';tip.style.top=(ev.clientY+14)+'px';});
n.el.addEventListener('click',()=>{n.lab.classList.toggle('on');n.el.classList.toggle('sel');});});
const find=wrap.querySelector('.netq');
function apply(){const q=find.value.trim().toLowerCase();let hits=0;
nodes.forEach(n=>{const hit=!q||n.label.toLowerCase().includes(q)||n.theme.toLowerCase().includes(q)||
(n.genes||'').toLowerCase().split(';').includes(q);n.hit=hit;hits+=hit;n.el.classList.toggle('dim',!hit);
n.lab.classList.toggle('dim',!hit);});
edges.forEach(e=>e.el.classList.toggle('dim',!(e.a.hit&&e.b.hit)));
wrap.querySelector('.nethits').textContent=q?hits+' of '+nodes.length+' pathways match':'';}
find.addEventListener('input',apply);
wrap.querySelector('.netall').addEventListener('change',ev=>box.classList.toggle('all',ev.target.checked));
const setVB=()=>svg.setAttribute('viewBox',vb.join(' '));
const at=ev=>{const p=svg.createSVGPoint();p.x=ev.clientX;p.y=ev.clientY;return p.matrixTransform(svg.getScreenCTM().inverse());};
const zoom=(k,p)=>{p=p||{x:vb[0]+vb[2]/2,y:vb[1]+vb[3]/2};const w=Math.min(Math.max(vb[2]*k,home[2]/12),home[2]*2.5);k=w/vb[2];
vb=[p.x-(p.x-vb[0])*k,p.y-(p.y-vb[1])*k,vb[2]*k,vb[3]*k];setVB();};
svg.addEventListener('wheel',ev=>{if(!(ev.ctrlKey||ev.metaKey))return;ev.preventDefault();zoom(ev.deltaY>0?1.15:1/1.15,at(ev));},{passive:false});
let grab=null;
svg.addEventListener('pointerdown',ev=>{if(ev.target.tagName==='circle')return;grab=at(ev);svg.classList.add('drag');svg.setPointerCapture(ev.pointerId);});
svg.addEventListener('pointermove',ev=>{if(!grab)return;const p=at(ev);vb[0]+=grab.x-p.x;vb[1]+=grab.y-p.y;setVB();});
const drop=()=>{grab=null;svg.classList.remove('drag');};svg.addEventListener('pointerup',drop);svg.addEventListener('pointercancel',drop);
wrap.querySelector('.netin').addEventListener('click',()=>zoom(1/1.3));
wrap.querySelector('.netout').addEventListener('click',()=>zoom(1.3));
wrap.querySelector('.nethome').addEventListener('click',()=>{vb=home.slice();setVB();});}
"""

JS = TABLE_JS + NET_JS + SIDE_JS + """
window.addEventListener('load',()=>{showTab(0);
document.querySelectorAll('.net').forEach(b=>drawNet(b,NETS[+b.dataset.i]));
document.querySelectorAll('.tbar').forEach(filterTable);});
"""

# column -> (header shown, explanation shown on hover)
COLUMNS = {
    "rank": ("Rank", "Position in the consensus ranking: tier first, then consensus score."),
    "tier_label": ("Tier", "ROBUST: significant in at least two tools from two method families, with consistent "
                           "direction and strong support. SUPPORTED: significant in at least two tools. "
                           "SINGLE-TOOL: significant in one tool only."),
    "term_name": ("Pathway", "Gene set; the link opens it in its source database."),
    "database": ("Database", ""),
    "consensus_score": ("Score", "Consensus score, 0-100: significance across tools (40%), share of tools that "
                                 "agree (30%), effect size (15%) and consistent direction (15%), reduced for very "
                                 "large or very general gene sets."),
    "tool_support": ("Tools", "Tools in which the pathway is significant / tools that cover its database."),
    "best_padj": ("Best adj. P", "Smallest adjusted P value across the tools."),
    "median_padj": ("Median adj. P", "Median adjusted P value across the tools that tested the pathway."),
    "rra_q": ("RRA q", "Robust Rank Aggregation: small when the pathway ranks near the top in most tools."),
    "loo_rank_range": ("Rank without one tool", "Best and worst consensus rank when each tool is left out in turn. "
                                                "A narrow range means the result does not hinge on one tool."),
    "depends_on": ("Depends on", "Tools without which the pathway is no longer significant in the consensus."),
    "n_hit_genes": ("Genes", "Number of input genes in the pathway (union over tools)."),
    "hit_genes": ("Hit genes", "Input genes in the pathway."),
    "theme_rank": ("Theme", "Themes are numbered T1, T2, … by tier, then score."),
    "theme_name": ("Name", "A theme is named after its best-scoring pathway."),
    "theme_score": ("Score", "Score of the best pathway, raised by 10% per additional database in the theme."),
    "n_terms": ("Pathways", "Number of significant pathways in the theme."),
    "databases": ("Databases", ""),
    "fragile": ("Fragile", "True when the theme's best local term loses significance if any one of its hit genes "
                           "is removed."),
    "core_genes": ("Core genes", "Genes found in most pathways of the theme, most frequent first."),
    "member_terms": ("Member pathways", ""),
    "gene": ("Gene", ""),
    "gene_score": ("Gene score", "Sum over themes of theme score x share of the theme's results that contain the "
                                 "gene (weighted by the input score for ranked lists)."),
    "n_themes": ("Themes", "Number of ROBUST/SUPPORTED themes that contain the gene."),
    "n_tools": ("Tools", "Number of tools whose significant pathways contain the gene."),
    "input_score": ("Input score", "The gene's score in the input (ranked lists only)."),
    "why": ("Why", ""),
    "term_id": ("ID", ""), "overlap": ("Hits", "Input genes in the gene set."),
    "term_size": ("Set size", "Genes in the gene set."), "pval": ("P", "Raw P value (empty when the tool reports "
                                                                        "adjusted values only)."),
    "padj": ("Adj. P", "Adjusted P value as reported by the tool."),
    "effect": ("Effect", "Fold enrichment, odds ratio or NES, depending on the tool."),
    "input": ("Input", ""), "symbol": ("Symbol", ""), "status": ("Mapping", ""),
}

# figure key -> how to read it (shown under the figure)
CAPTIONS = {
    "consensus_bar": "Top pathways of each theme. Bar length: consensus score; colour and T#: theme; "
                     "number: hit genes.",
    "evidence_bubble": "The same pathways, tool by tool. Larger, darker bubble: smaller adjusted P; grey dot: "
                       "tested but not significant; dash: the tool does not cover that database.",
    "theme_network": "Publication version of the network above. Each group is a theme, named above it. "
                     "Node size: gene-set size; fill: significance; "
                     "outline: tier; lines: shared hit genes.",
    "theme_tool": "How many significant pathways of each theme each tool reports. A theme found by one column "
                  "only rests on one tool.",
    "landscape": "All gene sets of the database, placed by gene overlap (grey). Coloured: the significant "
                 "consensus pathways; one colour and marker per map cluster, named in the legend by its top "
                 "significant pathway.",
    "key_gene_bubble": "Top key genes (rows) and the themes that contain them (columns). Bubble size: share of the "
                       "theme's pathways with the gene; colour: input score, or the number of tools for a plain "
                       "gene list. Genes and themes without a bubble are not drawn.",
    "gene_theme": "The same memberships as a heat map, with genes clustered by the themes they share.",
    "tool_overlap": "Agreement between tools: Jaccard index of their significant pathways (1 = identical sets).",
    "metascape_clusters": "Metascape's own term clusters (rows) against the consensus themes (columns): overlap of "
                          "their hit genes.",
}


def _e(x) -> str:
    return html.escape("" if x is None or (isinstance(x, float) and pd.isna(x)) else str(x))


def script_json(obj) -> str:
    """JSON that is safe inside a <script> element: no '<', '>' or '&' can end the element or start a
    comment, whatever the term names returned by a web service contain."""
    return (json.dumps(obj).replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026"))


def _fraction(v) -> float | None:
    a, _, b = str(v).partition("/")
    try:
        return float(a) / float(b) if float(b) else 0.0
    except ValueError:
        return None


def _fmt(v, col=""):
    if isinstance(v, (bool, np.bool_)):
        return f'<td data-v="{int(v)}">{"yes" if v else ""}</td>'
    if isinstance(v, numbers.Real) and not isinstance(v, numbers.Integral):
        v = float(v)
        if pd.isna(v):
            return '<td class="num"></td>'
        if "padj" in col or col.endswith("_p") or col.endswith("_q") or col in ("pval",):
            return f'<td class="num" data-v="{v}">{v:.2g}</td>'
        return f'<td class="num" data-v="{v}">{v:.2f}</td>'
    if isinstance(v, numbers.Integral):
        return f'<td class="num" data-v="{v}">{v}</td>'
    if col == "tool_support" and _fraction(v) is not None:
        return f'<td class="num" data-v="{_fraction(v):.4f}">{_e(v)}</td>'
    return f"<td>{_e(v)}</td>"


TIER_NUM = {"ROBUST": 1, "SUPPORTED": 2, "SINGLE-TOOL": 3}


def table(df: pd.DataFrame, cols: list[str], n: int = 100, badge_col: str | None = None,
          gene_cols=("hit_genes", "core_genes"), tools: bool | None = None) -> str:
    """Sortable table. With more than eight rows (or tools=True) it gets a filter box, and tier buttons
    when it has a tier column."""
    if df is None or df.empty:
        return "<p class=meta>No rows.</p>"
    cols = [c for c in cols if c in df.columns]
    head = ""
    for c in cols:
        label, tip = COLUMNS.get(c, (c, ""))
        head += f'<th title="{_e(tip)}">{_e(label)}</th>' if tip else f"<th>{_e(label)}</th>"
    shown = df.head(n)
    out = []
    if tools if tools is not None else len(shown) > 8:
        bar = '<div class="tbar"><input type="search" placeholder="Filter rows: pathway, gene, database…" ' \
              'aria-label="Filter rows">'
        if badge_col in cols:
            present = [t for t in TIER_NUM if (shown[badge_col].astype(str) == t).any()]
            if len(present) > 1:
                bar += "".join(f'<button type="button" data-tier="{TIER_NUM[t]}">{t}</button>' for t in present)
        out.append(bar + '<span class="count"></span></div>')
    out.append(f'<div class="scroll"><table><thead><tr>{head}</tr></thead><tbody>')
    for _, r in shown.iterrows():
        cells = []
        tier = TIER_NUM.get(str(r[badge_col]), 0) if badge_col in cols else 0
        for c in cols:
            v = r[c]
            if c == badge_col:
                cells.append(f'<td data-v="{tier}"><span class="badge b{tier}">{_e(v)}</span></td>')
            elif c in gene_cols and isinstance(v, str):
                g = v.split(";")
                # every gene stays in the row (title), so the filter box finds genes beyond the 15 shown
                more = f'<span title="{_e(", ".join(g[15:]))}"> … +{len(g) - 15}</span>' \
                       f'<span hidden>{_e(" ".join(g[15:]))}</span>' if len(g) > 15 else ""
                cells.append(f'<td class="genes">{_e(", ".join(g[:15]))}{more}</td>')
            elif c == "theme_rank":
                cells.append(f'<td class="num" data-v="{_e(v)}">T{_e(v)}</td>')
            elif c == "term_name" and "url" in df.columns and isinstance(r.get("url"), str) and r.get("url"):
                cells.append(f'<td><a href="{_e(r["url"])}" target="_blank" rel="noopener">{_e(v)}</a></td>')
            else:
                cells.append(_fmt(v, c))
        out.append(f'<tr data-tier="{tier}">' + "".join(cells) + "</tr>")
    out.append("</tbody></table></div>")
    if len(df) > n:
        out.append(f"<p class=meta>Showing {n} of {len(df)} rows — full table in the TSV/Excel files.</p>")
    return '<div class="tbl">' + "".join(out) + "</div>"


def _img(path, base: Path, caption: str = "") -> str:
    """PNG preview (click for full size), how to read it, and a link to the publication PDF next to it."""
    if not path:
        return ""
    rel = Path(path).relative_to(base)
    png, pdf = rel.as_posix(), rel.with_suffix(".pdf").as_posix()
    return (f'<figure><a href="{_e(png)}" target="_blank"><img loading="lazy" src="{_e(png)}" '
            f'alt="{_e(caption or rel.stem)}"></a>'
            f'<figcaption><span>{_e(caption)}</span><a href="{_e(pdf)}" target="_blank">PDF</a></figcaption></figure>')


def notes_html(messages, what: str = "run") -> str:
    """Errors and warnings as banners; informational notes folded into one line."""
    by = {"error": [], "warning": [], "info": []}
    for m in messages:
        by.get(note_level(m), by["warning"]).append(str(m))
    out = "".join(f'<div class="err">{_e(m)}</div>' for m in by["error"])
    out += "".join(f'<div class="warn">{_e(m)}</div>' for m in by["warning"])
    if by["info"]:
        n = len(by["info"])
        out += (f'<details class="info"><summary>{n} note{"s" if n > 1 else ""} on how this {what} was set up '
                f'(no action needed)</summary><ul>' + "".join(f"<li>{_e(m)}</li>" for m in by["info"])
                + "</ul></details>")
    return out


def findings_html(qr, alpha: float) -> str:
    items = []
    for f in key_findings(qr, alpha):
        if f["kind"] == "theme":
            t = TIER_NUM.get(f["tier"], 0)
            items.append(f'<li><span class="badge b{t}">{_e(f["tier"])}</span> <b>T{f["rank"]} {_e(f["name"])}</b>'
                         f' — {_e(f["text"])}</li>')
        else:
            items.append(f'<li class="f-{_e(f["kind"])}">{_e(f["text"])}</li>')
    return '<div class="findings"><h3>Key findings</h3><ul>' + "".join(items) + "</ul></div>"


def _network_html(i: int) -> str:
    return (f'<div class="netwrap"><div class="netbar">'
            f'<input type="search" class="netq" placeholder="Find a pathway or a gene, e.g. Stat1" '
            f'aria-label="Find a pathway or gene in the network">'
            f'<label><input type="checkbox" class="netall"> all labels</label>'
            f'<button type="button" class="netin" aria-label="Zoom in">+</button>'
            f'<button type="button" class="netout" aria-label="Zoom out">−</button>'
            f'<button type="button" class="nethome">Reset view</button><span class="nethits meta"></span></div>'
            f'<div class="net" data-i="{i}"></div>'
            f'<div class="netkey"><span><i style="background:var(--t1)"></i>ROBUST</span>'
            f'<span><i style="background:var(--t2)"></i>SUPPORTED</span>'
            f'<span><i style="background:var(--t3)"></i>SINGLE-TOOL</span>'
            f'<span>Node size: consensus score</span><span>Line: shared hit genes (κ ≥ 0.3)</span>'
            f'<span>Hover a node for its genes · click to keep its label · drag to move · Ctrl + wheel to zoom'
            f'</span></div></div>')


def render_html(run) -> str:
    base = run.outdir
    rq = run.request
    nets = []
    tabs = []
    bodies = []
    # a message about one list is shown in that list's tab, not above all of them
    run_notes, list_notes = split_notes(run.warnings, [qr.query.name for qr in run.queries])
    for i, qr in enumerate(run.queries):
        q = qr.query
        c = qr.consensus
        tabs.append(f'<button onclick="showTab({i})">{_e(q.name)}</button>')
        nets.append(qr.figures.get("_cy") or None)
        n_in = len(q.mapping) if q.mapping is not None else len(q.genes)
        cnt = c["tier_label"].value_counts() if len(c) else {}
        asked = [r for r in qr.tool_results if r.status != "skipped"]
        side: list[tuple[str, str, bool]] = [(f"top{i}", "Overview", False)]      # (id, label, sub-entry)
        b = [f'<h2 id="top{i}">{_e(q.name)}' + (" — ranked list" if q.is_ranked else "") + "</h2>"]
        b.append('<div class="cards">' + "".join(
            f'<div class="card"><b>{v}</b><span>{k}</span></div>' for k, v in [
                ("input genes", n_in), ("mapped", len(q.genes)),
                ("ROBUST pathways", cnt.get("ROBUST", 0) if len(c) else 0),
                ("SUPPORTED pathways", cnt.get("SUPPORTED", 0) if len(c) else 0),
                ("themes", len(qr.themes)),
                ("tools with results", f"{sum(r.status == 'ok' for r in qr.tool_results)} / {len(asked)}")])
                 + "</div>")
        b.append(f'<div id="find{i}">' + findings_html(qr, rq.alpha) + "</div>")
        side.append((f"find{i}", "Key findings", True))
        problems = tool_problems(qr)
        b.append(notes_html(([problems] if problems else []) + list_notes[q.name] + list(qr.warnings), "list"))
        # consensus
        side.append((f"cons{i}", "Consensus pathways", False))
        b.append(f'<h2 id="cons{i}">Consensus pathways</h2><p class=meta>Sorted by tier, then consensus score. '
                 f"A pathway counts as significant in a tool at adjusted P &lt; {rq.alpha:g}. Click a column header "
                 "to sort; hover a header for what the column means.</p>")
        b.append('<div class="grid2">' + _img(qr.figures.get("consensus_bar"), base, CAPTIONS["consensus_bar"])
                 + _img(qr.figures.get("evidence_bubble"), base, CAPTIONS["evidence_bubble"]) + "</div>")
        if len(c):
            pats = (rq.profile or {}).get("pathways_of_interest") or []
            if pats and "pathway_of_interest" in c.columns:
                poi = c[c["pathway_of_interest"] & (c["tier"] > 0)]
                b.append(f"<p class=meta>Pathways of interest ({_e(', '.join(str(p) for p in pats))}): "
                         f"{len(poi)} significant consensus term(s) match"
                         + (": " + _e("; ".join(poi["term_name"].astype(str).head(15))) if len(poi) else "") + ".</p>")
            side.append((f"constab{i}", "Pathway table", True))
            b.append(f'<div id="constab{i}">'
                     + table(c[c["tier"] > 0], ["rank", "tier_label", "term_name", "database", "consensus_score",
                                                "tool_support", "best_padj", "median_padj", "rra_q",
                                                "loo_rank_range", "depends_on", "n_hit_genes", "hit_genes"],
                             n=150, badge_col="tier_label") + "</div>")
        # themes
        side.append((f"themes{i}", "Themes", False))
        b.append(f'<h2 id="themes{i}">Themes</h2><p class=meta>Significant pathways that share hit genes are '
                 "grouped into a theme (kappa ≥ 0.3), across databases. One theme is one biological signal, "
                 "however many pathways report it.</p>")
        if nets[-1]:
            side.append((f"net{i}", "Interactive network", True))
            b.append(f'<div id="net{i}">' + _network_html(i) + "</div>")
        b.append(_img(qr.figures.get("theme_network"), base, CAPTIONS["theme_network"]))
        side.append((f"themefig{i}", "Tools and term map", True))
        b.append(f'<div class="grid2" id="themefig{i}" style="margin-top:18px">'
                 + _img(qr.figures.get("theme_tool"), base, CAPTIONS["theme_tool"]) + "".join(
                     _img(v, base, CAPTIONS["landscape"]) for k, v in qr.figures.items()
                     if k.startswith("landscape_")) + "</div>")
        side.append((f"themetab{i}", "Theme table", True))
        b.append(f'<div id="themetab{i}">'
                 + table(qr.themes, ["theme_rank", "tier_label", "theme_name", "theme_score", "n_terms",
                                     "databases", "best_padj", "fragile", "core_genes", "member_terms"], n=40,
                         badge_col="tier_label") + "</div>")
        # key genes
        side.append((f"genes{i}", "Key genes", False))
        b.append(f'<h2 id="genes{i}">Key genes for follow-up</h2><p class=meta>Genes that recur across the '
                 "ROBUST and SUPPORTED themes and across tools.</p>")
        b.append('<div class="grid2">' + _img(qr.figures.get("key_gene_bubble"), base, CAPTIONS["key_gene_bubble"])
                 + _img(qr.figures.get("gene_theme"), base, CAPTIONS["gene_theme"]) + "</div>")
        side.append((f"genetab{i}", "Gene table", True))
        b.append(f'<div id="genetab{i}">' + table(qr.key_genes, ["rank", "gene", "gene_score", "n_themes", "n_tools",
                                                                "input_score", "why"], n=60) + "</div>")
        # per tool
        st = pd.DataFrame([r.summary() for r in qr.tool_results])
        rows = "".join(
            f'<tr><td>{_e(s.tool)}</td><td>{_e(s.family)}</td><td class="st-{_e(s.status)}">{_e(s.status)}</td>'
            f'<td class="num" data-v="{s.runtime_s}">{s.runtime_s:.1f}s</td><td class="num">{s.n_significant}</td>'
            f'<td class="num">{s.n_tested}</td><td class="genes">{_e(s.message)}</td></tr>'
            for s in st.itertuples())
        side.append((f"tools{i}", "Per-tool results", False))
        b.append(f'<h2 id="tools{i}">Per-tool results</h2><div class=scroll><table><thead><tr><th>Tool</th>'
                 '<th>Family</th><th>Status</th><th>Time</th>'
                 f'<th title="Pathways with adjusted P &lt; {rq.alpha:g}">Significant</th><th>Tested</th>'
                 "<th>Note</th></tr></thead><tbody>" + rows + "</tbody></table></div>")
        b.append('<div class="grid2" style="margin-top:18px">'
                 + _img(qr.figures.get("tool_overlap"), base, CAPTIONS["tool_overlap"])
                 + _img(qr.figures.get("metascape_clusters"), base, CAPTIONS["metascape_clusters"]) + "</div>")
        for r in qr.tool_results:
            if r.status != "ok":
                continue
            figs = qr.figures.get(f"tool:{r.tool}", [])
            top = r.records.sort_values("padj").head(20)
            tid = f"tool{i}-{safe_folder(r.tool)}"
            side.append((tid, r.tool, True))
            b.append(f"<details id=\"{tid}\"><summary>{_e(r.tool)} — {_e(r.method)} ({r.summary()['n_significant']} "
                     f"significant)</summary>" + '<div class="grid2">' + "".join(_img(f, base) for f in figs)
                     + "</div>" + table(top, ["database", "term_name", "term_id", "overlap", "term_size", "pval",
                                               "padj", "effect", "hit_genes"], n=20) + "</details>")
        if q.mapping is not None:
            un = q.mapping[q.mapping["symbol"].isna()]
            side.append((f"map{i}", "ID mapping", False))
            b.append(f"<details id=\"map{i}\"><summary>ID mapping ({len(un)} unmapped)</summary>"
                     + table(q.mapping[q.mapping["status"] != "exact"], ["input", "symbol", "status"], n=300)
                     + "</details>")
        folder = getattr(q, "folder", "")
        if folder:
            side.append((f"files{i}", "Files", False))
            b.append(f'<p class="meta" id="files{i}">Files of this list: <a href="{_e(folder)}/results.xlsx">results.xlsx</a> · '
                     f'<a href="{_e(folder)}/consensus_terms.tsv">consensus_terms.tsv</a> · '
                     f'<a href="{_e(folder)}/themes.tsv">themes.tsv</a> · '
                     f'<a href="{_e(folder)}/key_genes.tsv">key_genes.tsv</a> · figures (PNG + PDF) in '
                     f"<code>{_e(folder)}/figures/</code></p>")
        nav = "".join(f'<a href="#{_e(k)}"' + (' class="sub"' if sub else "") + f">{_e(label)}</a>"
                      for k, label, sub in side)
        bodies.append(f'<section class="q" id="q{i}"><nav class="side" aria-label="Sections of {_e(q.name)}">'
                      f"<b>On this page</b>{nav}</nav><div class=\"qbody\">" + "".join(b) + "</div></section>")

    t = run.timings
    took = f"{t['total_s']} s (tools {t.get('tools_s', '?')} s)" if "total_s" in t else f"tools {t.get('tools_s', '?')} s"
    facts = [("Run", run.run_id), ("Organism", rq.organism),
             ("Background", f"{run.universe_size:,} genes ({run.universe_source})"),
             ("Databases", ", ".join(rq.databases)), ("Tools", ", ".join(rq.tools)),
             ("Significance", f"adjusted P < {rq.alpha:g}"), ("Time", took)]
    facts_html = '<div class="facts">' + "".join(f"<div><b>{_e(k)}</b>{_e(v)}</div>" for k, v in facts) + "</div>"
    note = f'<div class="meta">Project note: {_e(run.project_note)}</div>' if getattr(run, "project_note", "") else ""
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>PathwayAgent report</title>
<style>{CSS}</style></head><body>
<nav class="navbar"><div class="container"><a class="navbar-brand" href="#">PathwayAgent</a>
<ul class="navbar-nav"><li><a href="summary.txt" target="_blank">Summary</a></li><li><a href="methods.txt" target="_blank">Methods</a></li>
<li><a href="manifest.json" target="_blank">Manifest</a></li><li><a href="#about">About</a></li></ul></div></nav>
<div class="container">
<header><h1>PathwayAgent report</h1>{facts_html}{note}{notes_html(run_notes)}</header>
<nav class="tabs">{''.join(tabs)}</nav><main>{''.join(bodies)}</main>
<details id="about"><summary>About PathwayAgent</summary><p>PathwayAgent runs several pathway-enrichment tools at once and combines
them into a cross-tool consensus: robust themes, key genes and publication-ready figures. Developed by Hua Huang,
University of Pennsylvania. MIT License. Cite: Huang H. PathwayAgent: AI-Assisted Pathway Analysis and Interpretation (2026).
Contact: <a href="mailto:helenhuang.math@gmail.com">helenhuang.math@gmail.com</a>. The methods paragraph with tool and database versions is in
<a href="methods.txt" target="_blank">methods.txt</a>.</p></details>
<div class="footer-border"></div><div class="footer-copyright">Copyright © 2026 Hua Huang. PathwayAgent is released under the MIT License.</div>
</div><div class="tip" id="tip"></div>
<script>const NETS={script_json(nets)};{JS}</script></body></html>"""
