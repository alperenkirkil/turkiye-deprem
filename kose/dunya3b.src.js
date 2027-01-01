// Dünya köşesi: 3B küre. Derleme: kose/README.md
import {geoOrthographic,geoPath,geoGraticule10,geoContains,geoBounds,geoCentroid,geoArea} from "d3-geo";
import {feature,mesh} from "topojson-client";
import topo from "./ulkeler.json";

const U=feature(topo,topo.objects.u).features,SINIR=mesh(topo,topo.objects.u),IZGARA=geoGraticule10(),YER=6371,KAT=3,RAD=Math.PI/180;
U.forEach(f=>{f.kutu=geoBounds(f)});
const AD=Object.fromEntries(U.map(f=>[f.properties.k,f.properties.n])),TR=U.find(f=>f.properties.k==="TUR");
const sayi=(v,n)=>v.toLocaleString("tr-TR",{maximumFractionDigits:n,minimumFractionDigits:n});
const gunu=s=>new Date(s).toLocaleDateString("tr-TR",{day:"numeric",month:"long",year:"numeric",timeZone:"Europe/Istanbul"});
const YON={N:"kuzeyi",NNE:"kuzey-kuzeydoğusu",NE:"kuzeydoğusu",ENE:"doğu-kuzeydoğusu",E:"doğusu",ESE:"doğu-güneydoğusu",SE:"güneydoğusu",SSE:"güney-güneydoğusu",S:"güneyi",SSW:"güney-güneybatısı",SW:"güneybatısı",WSW:"batı-güneybatısı",W:"batısı",WNW:"batı-kuzeybatısı",NW:"kuzeybatısı",NNW:"kuzey-kuzeybatısı"};
const kacis=s=>String(s).replace(/[&<>"]/g,c=>({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));
const yer=s=>{if(/\?/.test(s||""))return "yer adı okunamadı";if(/^Pazarcik/.test(s))return "Pazarcık, Kahramanmaraş";const m=/^(\d+) km ([NESW]{1,3}) of (.+)$/.exec(s||"");return kacis(m?`${m[3].split(",")[0]}, ${m[1]} km ${YON[m[2]]||m[2]}`:s||"")};
const ALARM={RED:"kırmızı",ORANGE:"turuncu",YELLOW:"sarı",GREEN:"yeşil"};

function kur(V,S){
 const $=i=>document.getElementById(i),kap=$("kure"),c1=$("kure1"),c2=$("kure2"),a=c1.getContext("2d"),b=c2.getContext("2d");
 const D=((V.dunya_son||{}).m5||[]).map(q=>({z:q[0],e:q[1],b:q[2],d:Math.max(0,q[3]),m:q[4],k:q[5],y:q[6]})).sort((p,q)=>q.m-p.m);
 const L=((V.volkan_son||{}).liste||[]).map(v=>({...v,e:v.enlem,b:v.boylam}));
 const Y=V.magma?V.magma.volkan.map(v=>({ad:v.ad,e:v.enlem,b:v.boylam,kat:v.kat,son30:v.son30,ort:v.ortalama})):[];
 const TRH=new Set(V.tr_hucre||[]),uk=V.ulke||{};
 const ac={deprem:true,magma:true};let don=[-35,-33],yak=1,W=0,H=0,R=1,dpr=1,ust=null,surukle=false,renk={},kirli=true,gorunur=false;
 const oku=()=>{const s=getComputedStyle(document.documentElement);for(const k of["zemin","kart","yazi","soluk","cizgi","vurgu","fay","il","bas","sonr"])renk[k]=s.getPropertyValue("--"+k).trim();renk.koyu=matchMedia("(prefers-color-scheme:dark)").matches};
 const P=geoOrthographic().clipAngle(90).precision(.4),A=geoOrthographic().clipAngle(90).precision(.8).reflectX(true);
 const ayar=()=>{R=Math.min(W,H)/2*.93*yak;P.rotate([don[0],don[1]]).scale(R).translate([W/2,H/2]).clipExtent([[-2,-2],[W+2,H+2]]);A.rotate([don[0]+180,-don[1]]).scale(R).translate([W/2,H/2]).clipExtent([[-2,-2],[W+2,H+2]])};
 const boyut=()=>{W=kap.clientWidth;H=Math.round(Math.min(620,Math.max(320,W*.72)));dpr=Math.min(2,devicePixelRatio||1);for(const c of[c1,c2]){c.width=W*dpr;c.height=H*dpr;c.style.height=H+"px"}kap.style.height=H+"px";kirli=true};
 // derinlik r (1: yüzey) ile ekrandaki yer; z>0 bize bakan yarı
 const uc=(e,l,r=1)=>{const f=e*RAD,g=(l+don[0])*RAD,q=don[1]*RAD,x=Math.cos(f)*Math.sin(g),y=Math.sin(f),z=Math.cos(f)*Math.cos(g),y2=y*Math.cos(q)+z*Math.sin(q),z2=z*Math.cos(q)-y*Math.sin(q);return [W/2+R*r*x,H/2-R*r*y2,z2*r]};
 const halka=(c,x,y,r)=>{c.beginPath();c.arc(x,y,r,0,7)};
 const detay=()=>yak>=3.2&&TR;
 function taban(){a.setTransform(dpr,0,0,dpr,0,0);a.clearRect(0,0,W,H);const p=geoPath(P,a),cx=W/2,cy=H/2,ic=yak<2.6;
  const g=a.createRadialGradient(cx-R*.3,cy-R*.35,R*.05,cx,cy,R);g.addColorStop(0,`rgba(${renk.bas},${renk.koyu?.20:.07})`);g.addColorStop(1,`rgba(${renk.bas},${renk.koyu?.07:.24})`);halka(a,cx,cy,R);a.fillStyle=g;a.fill();
  if(ic&&!surukle){const q=geoPath(A,a);a.beginPath();q(SINIR);a.strokeStyle=renk.soluk;a.globalAlpha=.22;a.lineWidth=.6;a.stroke();a.globalAlpha=1}
  if(ac.magma&&ic)for(const[r,i,s]of[[3480/YER,.22,.08],[1220/YER,.45,.16]]){const h=a.createRadialGradient(cx-R*r*.3,cy-R*r*.3,1,cx,cy,R*r);h.addColorStop(0,`rgba(255,196,92,${i})`);h.addColorStop(1,`rgba(214,74,30,${s})`);halka(a,cx,cy,R*r);a.fillStyle=h;a.fill();a.strokeStyle="rgba(214,74,30,.45)";a.lineWidth=1;a.stroke()}
  a.beginPath();p(IZGARA);a.strokeStyle=renk.cizgi;a.globalAlpha=.6;a.lineWidth=.6;a.stroke();a.globalAlpha=1;
  for(const f of U){a.beginPath();p(f);const t=f===TR;a.fillStyle=t?renk.vurgu:renk.koyu?"#7f928c":"#8fa29b";a.globalAlpha=t?(detay()?.10:.55):ic?.30:.38;a.fill()}a.globalAlpha=1;
  a.beginPath();p(SINIR);a.strokeStyle=renk.yazi;a.globalAlpha=.55;a.lineWidth=.7;a.stroke();a.globalAlpha=1;
  halka(a,cx,cy,R);a.strokeStyle=renk.soluk;a.lineWidth=1;a.stroke();
  if(detay()){const q=S.durum(),enb=Math.max(...[...TRH].map(i=>q.A[i])),h=V.hucre_boyu,b0=V.boylam[0],e0=V.enlem[0];
   q.A.forEach((v,i)=>{if(!TRH.has(i))return;const l=b0+(i%V.nx)*h,e=e0+Math.floor(i/V.nx)*h,n=[[e,l],[e,l+h],[e+h,l+h],[e+h,l]].map(z=>uc(...z));if(n[0][2]<.1)return;a.beginPath();n.forEach((z,j)=>j?a.lineTo(z[0],z[1]):a.moveTo(z[0],z[1]));a.closePath();a.fillStyle=`rgba(${renk.bas},${(.9*Math.sqrt(v/enb)).toFixed(3)})`;a.fill()});
   const cizgi=(M,r,w,o)=>{a.beginPath();M.forEach(l=>l.forEach((n,i)=>{const z=uc(n[1],n[0]);i?a.lineTo(z[0],z[1]):a.moveTo(z[0],z[1])}));a.strokeStyle=r;a.lineWidth=w;a.globalAlpha=o;a.stroke();a.globalAlpha=1};
   cizgi((V.harita||{}).iller||[],renk.soluk,.5,.5);cizgi((V.faylar||[]).map(f=>f.cizgi),renk.fay,2,.85);
   a.beginPath();p(TR);a.strokeStyle=renk.yazi;a.lineWidth=1.3;a.stroke();
   a.font="12px system-ui,sans-serif";a.lineJoin="round";for(const[n,e,l]of V.il_yeri){if(yak<8&&!S.sehir.includes(n))continue;if(yak<5.5&&!["İstanbul","Ankara","İzmir","Antalya","Adana","Trabzon","Erzurum","Van","Elazığ","Gaziantep"].includes(n))continue;const z=uc(e,l);a.fillStyle=renk.yazi;halka(a,z[0],z[1],1.8);a.fill();a.strokeStyle=renk.kart;a.lineWidth=3;a.strokeText(n,z[0]+5,z[1]-4);a.fillText(n,z[0]+5,z[1]-4)}}
  if(ac.magma&&yak<1.5&&W>520){a.font="12px system-ui,sans-serif";a.textAlign="center";a.fillStyle=renk.yazi;a.strokeStyle=renk.kart;a.lineWidth=3;for(const[t,y]of[["İç çekirdek",cy+4],["Dış çekirdek (sıvı demir)",cy+R*.40],["Manto",cy+R*.70]]){a.strokeText(t,cx,y);a.fillText(t,cx,y)}a.textAlign="left"}}
 const olcek=()=>Math.min(2.2,Math.pow(yak,.45))*Math.max(.75,Math.min(1,W/800));
 const drenk=d=>d<70?(renk.koyu?"#ffb04a":"#d97706"):d<300?(renk.koyu?"#f472b6":"#be185d"):(renk.koyu?"#a5b4fc":"#4338ca");
 let N=[];// imleçle bulunabilen noktalar
 function ustkat(t){b.setTransform(dpr,0,0,dpr,0,0);b.clearRect(0,0,W,H);N=[];const s=olcek();
  if(ust&&ust.f){b.beginPath();geoPath(P,b)(ust.f);if(!(ust.f===TR&&detay())){b.fillStyle=renk.vurgu;b.globalAlpha=.22;b.fill()}b.globalAlpha=1;b.strokeStyle=renk.vurgu;b.lineWidth=2;b.stroke()}
  if(ac.deprem){const Q=D.map(d=>({d,n:uc(d.e,d.b,1-d.d*KAT/YER),s:uc(d.e,d.b)})).sort((p,q)=>p.n[2]-q.n[2]);
   for(const{d,n,s:y}of Q){const on=y[2]>0;if(!on&&yak>1.6)continue;if(n[0]<-20||n[0]>W+20||n[1]<-20||n[1]>H+20)continue;const r=(1.6+Math.pow(1.75,d.m-5)*1.5)*s;
    if(on&&d.d>=70){b.beginPath();b.moveTo(y[0],y[1]);b.lineTo(n[0],n[1]);b.strokeStyle=drenk(d.d);b.globalAlpha=.35;b.lineWidth=1;b.stroke()}
    halka(b,n[0],n[1],r);b.fillStyle=drenk(d.d);b.globalAlpha=on?.85:.16;b.fill();if(on){b.globalAlpha=1;b.strokeStyle=renk.kart;b.lineWidth=.8;b.stroke();N.push({x:n[0],y:n[1],r,d})}}b.globalAlpha=1}
  if(ac.magma){const nabiz=.5+.5*Math.sin(t/700);
   for(const v of L){const n=uc(v.e,v.b),u=uc(v.e,v.b,1+.055/Math.pow(yak,.6));if(n[2]<=0)continue;const r=7*s;
    const g=b.createRadialGradient(n[0],n[1],0,n[0],n[1],r*(1.7+.7*nabiz));g.addColorStop(0,"rgba(255,120,20,.75)");g.addColorStop(1,"rgba(255,80,0,0)");halka(b,n[0],n[1],r*(1.7+.7*nabiz));b.fillStyle=g;b.fill();
    b.beginPath();b.moveTo(n[0],n[1]);b.lineTo(u[0],u[1]);b.strokeStyle="#ff6a13";b.lineWidth=2.2*s;b.lineCap="round";b.stroke();ucgen(n[0],n[1],r*.75,"#c2290a");N.push({x:n[0],y:n[1],r:r+2,v})}
   if(yak>=2.2)for(const v of Y){const n=uc(v.e,v.b);if(n[2]<=0)continue;const r=5.5*s,h=v.kat>1.1;ucgen(n[0],n[1],r*.8,h?"#e07b00":renk.soluk);N.push({x:n[0],y:n[1],r:r+2,t:v})}}
  if(ust&&ust.n){const q=N.find(n=>n.d===ust.n.d&&n.v===ust.n.v&&n.t===ust.n.t);if(q){halka(b,q.x,q.y,q.r+4);b.strokeStyle=renk.vurgu;b.lineWidth=2.5;b.stroke()}}}
 function ucgen(x,y,r,f){b.beginPath();b.moveTo(x,y-r);b.lineTo(x+r,y+r*.8);b.lineTo(x-r,y+r*.8);b.closePath();b.fillStyle=f;b.fill();b.strokeStyle=renk.kart;b.lineWidth=1;b.stroke()}
 const sakin=matchMedia("(prefers-reduced-motion:reduce)");let hedef=null,son=0;
 function kare(t){if(!gorunur)return;requestAnimationFrame(kare);if(hedef){const u=Math.min(1,(t-hedef.t0)/hedef.sure),e=u<.5?2*u*u:1-Math.pow(-2*u+2,2)/2;don=[hedef.a[0]+hedef.d*e,hedef.a[1]+(hedef.b[1]-hedef.a[1])*e];yak=Math.exp(Math.log(hedef.ya)+(Math.log(hedef.yb)-Math.log(hedef.ya))*e);kirli=true;if(u>=1)hedef=null}
  const k=kirli;if(k){ayar();taban();kirli=false}if(k||(ac.magma&&L.length&&!sakin.matches&&t-son>60)){ustkat(sakin.matches?0:t);son=t}}
 const git=(b_,y)=>{const d=((b_[0]-don[0]+540)%360+360)%360-180;if(sakin.matches){don=b_;yak=y;kirli=true;return}hedef={a:[...don],b:b_,d,ya:yak,yb:y,t0:performance.now(),sure:900}};
 const sinir=y=>Math.max(1,Math.min(16,y));
 // ---- bilgi metinleri
 const satir=(t,q)=>`<div>${t}: <b>M${sayi(q[1],1)}</b>, ${gunu(q[0])}<br><span class="soluk">${yer(q[5])} · ${q[4]} km derinde</span></div>`;
 function ulkeYaz(f,uzun){const k=f.properties.k,q=uk[k],tr=k==="TUR",n=D.filter(d=>d.k===k).length,v=L.filter(z=>z.ulke===k);let t=`<b>${kacis(f.properties.n)}</b>`;
  if(tr)t+=S.turkiye();
  if(!q)t+="<div>1990’dan beri M5 ve üstü deprem kaydı yok.</div>";
  else{if(q[1]){t+=satir("Son büyük deprem (M6+)",q[1]);if(q[2][0]!==q[1][0])t+=satir("1990’dan beri en büyüğü",q[2]);t+=`<div class="soluk">1990’dan beri M6+: ${q[0]} deprem</div>`}else{t+="<div>1990’dan beri M6+ deprem yok.</div>"+satir("Son M5+",q[3])}}
  if(n||uzun)t+=`<div class="soluk">Son 30 günde M5+: ${n||"yok"}</div>`;if(v.length)t+=`<div>Etkin volkan: ${v.slice(0,6).map(z=>kacis(z.ad)).join(", ")}${v.length>6?` ve ${v.length-6} tane daha`:""}</div>`;return t}
 const noktaYaz=n=>n.d?`<b>M${sayi(n.d.m,1)} deprem</b><div>${new Date(n.d.z).toLocaleString("tr-TR",{dateStyle:"long",timeStyle:"short",timeZone:"Europe/Istanbul"})}</div><div class="soluk">${yer(n.d.y)} · ${sayi(n.d.d,0)} km derinde</div>`
  :n.v?`<b>${kacis(n.v.ad)}</b>${n.v.ulke?" · "+kacis(AD[n.v.ulke]):""}<div>Etkin volkan${n.v.bas?`; kayıt ${gunu(n.v.bas)} tarihinden beri açık`:""}.</div>${n.v.alarm?`<div>USGS uyarı rengi: ${ALARM[n.v.alarm]||kacis(n.v.alarm)}</div>`:""}`
  :`<b>${kacis(n.t.ad)}</b> · Türkiye çevresindeki genç volkan<div>40 km çevresinde son 30 günde ${n.t.son30} deprem (ortalama ${sayi(n.t.ort,1)})</div><div class="soluk">${n.t.kat>1.1?"Deprem sayısı olağanın üstünde; tek başına magma kanıtı değildir.":"Olağan dışı artış yok."}</div>`;
 function bul(x,y){let n=null,u=1e9;for(const q of N){const d=Math.hypot(q.x-x,q.y-y);if(d<q.r+4&&d<u){u=d;n=q}}if(n)return{n};
  if(Math.hypot(x-W/2,y-H/2)>=R)return null;const g=P.invert([x,y]);if(!g)return null;
  const f=U.filter(f=>{const[[x0,y0],[x1,y1]]=f.kutu;return g[1]>=y0-.3&&g[1]<=y1+.3&&(x0<=x1?g[0]>=x0-.3&&g[0]<=x1+.3:g[0]>=x0||g[0]<=x1)}).sort((p,q)=>geoArea(p)-geoArea(q)).find(f=>geoContains(f,g));
  return f?{f,g}:null}
 const ayni=(p,q)=>(!p&&!q)||(p&&q&&p.f===q.f&&(p.n?p.n.d||p.n.v||p.n.t:0)===(q.n?q.n.d||q.n.v||q.n.t:0));
 function metin(q){if(q.n)return noktaYaz(q.n);if(q.f===TR&&detay()){const h=V.hucre_boyu,i=Math.floor((q.g[1]-V.enlem[0])/h)*V.nx+Math.floor((q.g[0]-V.boylam[0])/h);return S.hucre(i,q.g)||ulkeYaz(q.f)}return ulkeYaz(q.f)}
 function goster(ev,q){const B=$("ipucu");if(!q){B.hidden=true;return}B.innerHTML=metin(q);B.hidden=false;const r=B.getBoundingClientRect();let x=ev.clientX+16,y=ev.clientY+16;if(x+r.width>innerWidth-8)x=ev.clientX-r.width-16;if(y+r.height>innerHeight-8)y=ev.clientY-r.height-16;B.style.left=Math.max(8,Math.min(x,innerWidth-r.width-8))+"px";B.style.top=Math.max(8,y)+"px"}
 const sec=q=>{if(!ayni(ust,q)){ust=q;ustkat(performance.now())}else ust=q};
 const yaz=(t)=>{$("kurebilgi").innerHTML=t};
 const pt=e=>{const r=c2.getBoundingClientRect();return[e.clientX-r.left,e.clientY-r.top]};
 const PT=new Map();let ara=0,oynadi=false;
 c2.addEventListener("pointerdown",e=>{hedef=null;PT.set(e.pointerId,[e.clientX,e.clientY]);oynadi=false;if(PT.size===2){const[p,q]=[...PT.values()];ara=Math.hypot(p[0]-q[0],p[1]-q[1])}});
 c2.addEventListener("pointermove",e=>{const o=PT.get(e.pointerId);if(o){const dx=e.clientX-o[0],dy=e.clientY-o[1],n=PT.size;if(!oynadi&&Math.hypot(dx,dy)<4)return;if(!oynadi)try{c2.setPointerCapture(e.pointerId)}catch(_){}oynadi=surukle=true;$("ipucu").hidden=true;
   PT.set(e.pointerId,[e.clientX,e.clientY]);if(n===2){const[p,q]=[...PT.values()],d=Math.hypot(p[0]-q[0],p[1]-q[1]);if(ara>0&&d>0)yak=sinir(yak*d/ara);ara=d}
   const k=57.3/R/n;don=[don[0]+dx*k,Math.max(-89,Math.min(89,don[1]-dy*k))];kirli=true;return}
  if(e.pointerType==="mouse"){const q=bul(...pt(e));sec(q);goster(e,q);c2.style.cursor=q?"pointer":"grab"}});
 const birak=e=>{PT.delete(e.pointerId);ara=0;if(surukle){surukle=false;kirli=true}};["pointerup","pointercancel"].forEach(n=>c2.addEventListener(n,birak));
 c2.addEventListener("pointerleave",e=>{if(e.pointerType==="mouse"&&!PT.size){sec(null);$("ipucu").hidden=true}});
 c2.addEventListener("click",e=>{if(oynadi)return;const q=bul(...pt(e));sec(q);if(!q){$("ipucu").hidden=true;return}yaz(metin(q)+(q.n&&q.n.v?`<div><a href="${kacis(q.n.v.kaynak)}" rel="noopener" style="color:var(--vurgu)">Kaynak kaydı</a></div>`:""));if(q.f===TR&&!detay()){$("ipucu").hidden=true;turkiye()}else goster(e,q)});
 c2.addEventListener("wheel",e=>{if(!e.ctrlKey&&!e.metaKey)return;e.preventDefault();hedef=null;yak=sinir(yak*Math.exp(-e.deltaY*.0025));kirli=true},{passive:false});
 const turkiye=()=>git([-35.3,-39],Math.min(9,6.2*Math.min(1.3,Math.max(.75,H/520))));
 $("k1").onclick=()=>git(don,sinir(yak*1.6));$("k2").onclick=()=>git(don,sinir(yak/1.6));$("k0").onclick=()=>git([-35,-33],1);$("ktr").onclick=turkiye;
 for(const[k,t]of[["deprem","Depremler"],["magma","Magma ve volkanlar"]]){const d=$("k"+k),y=()=>{d.textContent=t+(ac[k]?": açık":": kapalı");d.setAttribute("aria-pressed",ac[k])};y();d.onclick=()=>{ac[k]=!ac[k];y();document.querySelectorAll(`[data-kure=${k}]`).forEach(n=>n.hidden=!ac[k]);kirli=true}}
 const se=$("kulke");U.map(f=>[f.properties.n,f.properties.k]).sort((p,q)=>p[0].localeCompare(q[0],"tr")).forEach(([n,k])=>{const o=document.createElement("option");o.value=k;o.textContent=n;se.appendChild(o)});
 se.onchange=()=>{const f=U.find(q=>q.properties.k===se.value);if(!f)return;ust={f};yaz(ulkeYaz(f,true));if(f===TR)return turkiye();const c=geoCentroid(f);git([-c[0],-c[1]],sinir(Math.min(6,Math.max(1.3,1.1/Math.sqrt(geoArea(f)+.02)))))};
 oku();boyut();matchMedia("(prefers-color-scheme:dark)").addEventListener("change",()=>{oku();kirli=true});new ResizeObserver(()=>{if(kap.clientWidth!==W)boyut()}).observe(kap);
 new IntersectionObserver(g=>{const y=g[g.length-1].isIntersecting;if(y&&!gorunur){gorunur=true;requestAnimationFrame(kare)}else if(!y)gorunur=false}).observe(kap);
 return{yenile:()=>{kirli=true},bak:(b_,e,y)=>git([-b_,-e],y)}}
window.DunyaKosesi={kur,ad:AD};
