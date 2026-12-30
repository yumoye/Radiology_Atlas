// English and Chinese. Load this file first in the head of a page, without defer:
//   <script src="i18n/lang.js" data-dict="atlas"></script>     data-dict: the dictionary i18n/zh/atlas.js; leave it out if the page has texts of its own in both languages
// English is the text of the pages and data files themselves. In Chinese every text that appears in the page is looked up in the dictionary, by its English wording,
// and replaced before it is painted. What a page draws on a canvas, it has to look up itself with Tr(). See "Languages" in README.md.
{
let lang='en';
try{const u=new URLSearchParams(location.search).get('lang');if(u==='zh'||u==='en')localStorage.setItem('lang',u);lang=u==='zh'||u==='en'?u:localStorage.getItem('lang')==='zh'?'zh':'en'}catch(e){}
const zh=lang==='zh',here=document.currentScript,root=document.documentElement,base=here.src.replace(/[^/]*$/,''),dict=here.dataset.dict;
const D=new Map(),H=new Map(),P=[],memo=new Map(),norm=s=>s.replace(/\s+/g,' ').trim();
window.LANG=lang;
// the Chinese for an English text, or the text itself. place: where the same English word needs another Chinese one ('window' for the presets)
const find=(s,place)=>{const k=norm(s);if(!k)return null;const m=place+'|'+k;let r=memo.get(m);if(r!==undefined)return r;
 r=place&&D.get(m)||D.get(k);if(r==null){r=null;if(/[A-Za-z]/.test(k))for(const[p,f]of P){const g=p.exec(k);if(g&&(r=f(...g.slice(1)))!=null)break}r=r??null}
 if(memo.size>20000)memo.clear();memo.set(m,r);return r};
window.Tr=zh?(s,place)=>find(s,place)??s:s=>s;
// texts: {English: Chinese}. blocks: the same for blocks with links or other marks inside. patterns: [[RegExp, (groups) => Chinese or null]]
Tr.add=(texts,blocks,patterns)=>{for(const k in texts)D.set(norm(k),texts[k]);const t=document.createElement('template');for(const k in blocks){t.innerHTML=k;H.set(norm(t.innerHTML),blocks[k])}if(patterns)P.push(...patterns);memo.clear()};
// the names and notes of one scan (i18n/zh/<name>.json); needed before they are shown
const files={};
Tr.load=name=>!zh?Promise.resolve():files[name]||(files[name]=fetch(base+'zh/'+name+'.json').then(r=>{if(!r.ok)throw Error(name);return r.json()}).then(d=>Tr.add(d)).catch(e=>{console.error(e);delete files[name]}));

// ---- the page
if(zh){
 root.lang='zh-CN';if(dict)document.write(`<script src="${base}zh/${dict}.js"><\/script>`);
 const ATTR=['title','placeholder','aria-label','alt'],SKIP=/^(SCRIPT|STYLE|TEXTAREA|CANVAS)$/,BLOCK='p,li,h1,h2,h3,dd,dt,#src';
 const text=n=>{const e=n.parentElement;if(!e||SKIP.test(e.tagName)||e.dataset.own!=null||(e.tagName==='TITLE'&&document.readyState==='loading'))return;const r=find(n.data,e.closest('#pre,#wins')?'window':'');if(r!=null&&r!==n.data)n.data=r};
 const attrs=e=>{for(const a of ATTR){const v=e.getAttribute(a);if(v){const r=find(v,'');if(r!=null&&r!==v)e.setAttribute(a,r)}}};
 const block=e=>{if(e.firstElementChild&&e.matches(BLOCK)){const r=H.get(norm(e.innerHTML));if(r!=null)e.innerHTML=r}};
 const walk=n=>{if(n.nodeType===3)text(n);else if(n.nodeType===1&&!SKIP.test(n.tagName)){attrs(n);block(n);for(const c of[...n.childNodes])walk(c)}else if(n.nodeType===1)attrs(n)};
 const see=new MutationObserver(L=>{for(const m of L){if(m.type==='characterData')text(m.target);else if(m.type==='attributes')attrs(m.target);
  else{const e=m.target.closest&&m.target.closest(BLOCK);if(e&&m.addedNodes.length)block(e);for(const n of m.addedNodes)if(n.isConnected)walk(n)}}});
 see.observe(root,{subtree:true,childList:true,characterData:true,attributes:true,attributeFilter:ATTR});
 document.addEventListener('DOMContentLoaded',()=>walk(root)); // also what was parsed before the dictionary came
}

// ---- the switch, in the page's header. A page that would lose something listens for "language-ask" and calls preventDefault()
const choose=l=>{if(l===lang||!dispatchEvent(new CustomEvent('language-ask',{detail:l,cancelable:true})))return;
 try{localStorage.setItem('lang',l)}catch(e){}
 const u=new URL(location.href);if(u.searchParams.has('lang')){u.searchParams.set('lang',l);history.replaceState(null,'',u)}location.reload()};
document.addEventListener('DOMContentLoaded',()=>{
 const at=document.querySelector('.hbar')||document.querySelector('header')||document.querySelector('main');if(!at||document.querySelector('.lang'))return;
 const box=document.createElement('div');box.className='lang';box.setAttribute('role','group');box.setAttribute('aria-label','Language / 语言');
 for(const[l,name,full]of[['en','EN','English'],['zh','中文','中文']]){const b=document.createElement('button');b.type='button';b.textContent=name;b.lang=l==='zh'?'zh-CN':'en';b.title=full;b.setAttribute('aria-pressed',l===lang);b.onclick=()=>choose(l);box.append(b)}
 const rail=document.querySelector('.rail');if(rail){ // the viewer on a phone or a narrow window has no room in the header: the switch is a button of the rail
  const o=lang==='zh'?'en':'zh',b=document.createElement('button');b.type='button';b.className='lang-rail';b.lang=o==='zh'?'zh-CN':'en';b.setAttribute('aria-label',o==='zh'?'中文':'English');
  b.innerHTML='<svg aria-hidden="true" viewBox="0 0 24 24"><circle cx="12" cy="12" r="9"/><path d="M3 12h18M12 3c3 3 3 15 0 18M12 3c-3 3-3 15 0 18"/></svg>'+(o==='zh'?'中文':'English');b.onclick=()=>choose(o);rail.append(b)}
 const burger=at.querySelector('.burger');burger?burger.before(box):at.append(box);
});
const css=document.createElement('style');
css.textContent=`.lang{display:flex;flex:none;gap:2px;padding:3px;border-radius:12px;background:#151b23;pointer-events:auto}
.lang button{all:unset;box-sizing:border-box;cursor:pointer;min-height:38px;padding:0 11px;border-radius:9px;display:flex;align-items:center;font:600 14px/1 "Instrument Sans",system-ui,sans-serif;color:#a5b2c1;white-space:nowrap}
.lang button:hover{color:#eef3f9}.lang button[aria-pressed=true]{background:#a9cbff!important;color:#0c1a2e!important}.lang button:focus-visible{outline:2px solid #a9cbff;outline-offset:2px}
header>.lang{margin-left:auto}.hbar>.lang{position:relative;z-index:1;margin-left:14px;background:rgba(169,203,255,.13)}main>.lang{position:absolute;top:24px;right:24px}
.lang-rail{display:none!important}
@media(max-width:1180px){.rail .lang-rail{display:flex!important}.rail~.view .lang{display:none}}
@media(max-width:860px){.lang{padding:0;background:rgba(169,203,255,.13)}.lang button{min-height:44px;color:#eef3f9}.lang button[aria-pressed=true]{display:none} /* a phone has room for one button: the other language */
.hbar>.lang{margin:0 8px}.hbar>.logo{flex:0 1 auto;margin-right:auto;min-width:0}.hbar>.logo img{max-width:100%;object-fit:contain;object-position:left}main>.lang{right:20px}
header>.home{order:-3}header>h1{order:-2}header>#mod{order:-2}header>.lang{order:-1}header>h1:not(:has(~#mod)){flex:1 1 calc(100% - 180px);min-width:0}}
:lang(zh-CN){line-break:strict}`;
document.head.append(css);
}
