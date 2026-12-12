// Orbit B on the sky, measured positions and registered real-exposure strips.
"use strict";
(() => {
  const get = id => document.getElementById(id);
  const make = (tag, parent, label, cls) => {
    const node = document.createElement(tag);
    if (label) node.textContent = label;
    if (cls) node.className = cls;
    parent.append(node);
    return node;
  };
  const load = async name => {
    const r = await fetch(ROOT + "data/p1574_" + name + ".json");
    if (!r.ok) throw Error(name);
    return r.json();
  };
  function draw({geocentric, measured}) {
    const host = get("skytrack");
    const svg = el("svg", {viewBox:"0 0 740 380", role:"img",
      "aria-label":tr("Apparent geocentric path and 25 positions, 2016–2023","2016–2023 年地心视轨迹与 25 个观测位置")}, host);
    const X = a => 714 - 59*(a-4), Y = d => 332 - 59*(d-2);
    for (let a=4; a<=15; a++) {
      el("line",{x1:X(a),x2:X(a),y1:Y(7),y2:Y(2),stroke:C.grid},svg);
      txt(svg,X(a),354,a+"°",{"text-anchor":"middle"});
    }
    for(let d=2;d<=7;d++){
      el("line",{x1:X(15),x2:X(4),y1:Y(d),y2:Y(d),stroke:C.grid},svg);
      txt(svg,52,Y(d)+5,d+"°",{"text-anchor":"end"});
    }
    txt(svg,68,21,tr("Declination ↑","赤纬 ↑"));
    txt(svg,385,377,tr("← Right ascension","← 赤经"),{"text-anchor":"middle"});
    el("polyline",{points:geocentric.map(([a,d])=>X(a)+","+Y(d)).join(" "),
      stroke:"#75b5fa",fill:"none","stroke-width":2},svg);
    const points = new Map();
    for (const [time,a,d] of measured) {
      const year = time.slice(0,4);
      if (!points.has(year)) points.set(year,[]);
      points.get(year).push(el("circle",{cx:X(a),cy:Y(d),r:4.5,fill:"#ffc078"},svg));
    }
    const labels = {2016:[-16,-32],2018:[-4,45],2019:[-5,-43],2020:[0,45],2023:[0,-35]};
    for(const [year, marks] of points){
      const px=+marks[0].getAttribute("cx"), py=+marks[0].getAttribute("cy");
      const [dx,dy]=labels[year];
      el("line",{x1:px,y1:py,x2:px+dx,y2:py+dy-Math.sign(dy)*13,stroke:"#bd9060"},svg);
      txt(svg,px+dx,py+dy+5,year,{"text-anchor":"middle",class:"yeartext"});
    }
    // The sky path almost doubles back on itself. Separate the years in time.
    const timePlot = el("svg",{viewBox:"0 0 740 185",role:"img",
      "aria-label":tr("Right ascension over time","赤经随时间的变化")},host);
    const start=Date.parse(measured[0][0]+"Z"), end=Date.parse(measured.at(-1)[0]+"Z");
    const T=t=>65+649*(t-start)/(end-start), A=a=>155-10*(a-4);
    txt(timePlot,65,28,tr("Right ascension ↑","赤经 ↑"));
    for(let year=2017;year<=2023;year++){
      const x=T(Date.UTC(year,0));
      el("line",{x1:x,x2:x,y1:37,y2:155,stroke:C.grid},timePlot);
      txt(timePlot,x,179,year,{"text-anchor":"middle"});
    }
    for(const a of [5,10,15]){
      txt(timePlot,52,A(a)+5,a+"°",{"text-anchor":"end"});
      el("line",{x1:65,x2:714,y1:A(a),y2:A(a),stroke:C.grid},timePlot);
    }
    el("polyline",{points:geocentric.map(([a],i)=>T(Math.min(end,start+i*3*86400000))+","+A(a)).join(" "),
      stroke:"#75b5fa",fill:"none","stroke-width":2.5},timePlot);
    for(const [utc,a] of measured)
      el("circle",{cx:T(Date.parse(utc+"Z")),cy:A(a),r:4.5,fill:"#ffc078"},timePlot);
    const det=measured.filter(p=>p[3]==="Euclid-2023");
    const ground=measured.find(p=>p[3]==="DECam-2023");
    const factor=Math.cos(det[0][2]*Math.PI/180);
    for (const wide of [false,true]) {
      const title=wide?tr("Two viewpoints","两处观测位置") : tr("Euclid · 11 exposures","Euclid · 11 次曝光");
      const g=el("svg",{viewBox:"0 0 440 265",role:"img","aria-label":title},get(wide?"two-sites":"short-arc"));
      const scale=wide?5.4:125;
      const loc=p=>[370-(p[1]-det[0][1])*3600*factor*scale,
        (wide?210:165)-(p[2]-det[0][2])*3600*scale];
      txt(g,18,26,title);
      for (const p of det) {
        const [cx,cy]=loc(p);
        el("circle",{cx,cy,r:wide?3.5:5,fill:"#73bbff"},g);
      }
      if (wide) {
        const [cx,cy]=loc(ground);
        el("circle",{cx,cy,r:6,fill:"#ffc078"},g);
        txt(g,cx+12,cy+5,"DECam");
        txt(g,366,190,"Euclid",{"text-anchor":"end"});
      } else {
        txt(g,366,191,"30 Dec · 18:48",{"text-anchor":"end"});
        txt(g,49,55,"31 Dec · 07:33");
      }
      const size=wide?10:1;
      el("path",{d:"M22 237h"+size*scale,stroke:"#ccd4df","stroke-width":2},g);
      txt(g,32+size*scale,243,size+"″");
      txt(g,416,243,"UTC",{"text-anchor":"end"});
    }
    const tbody = get("positions");
    for(const [time,a,d,key] of measured.slice().reverse()){
      const row = tbody.insertRow();
      const instrument=key.endsWith("2023") ? key.split("-")[0] : +time.slice(0,4)<2019 ? "DES" : "Subaru";
      [time.replace("T"," "),instrument,a.toFixed(6)+"°",d.toFixed(6)+"°"].forEach(v=>row.insertCell().textContent=v);
    }
  }
  function strip(host, key, {fixed,width,frames}) {
    const euclid = key === "VIS";
    const box = make("div",host,null,"film");
    const head = make("div",box,null,"film-head");
    const day=frames[0].utc.slice(0,10);
    const commonDay=frames.every(f=>f.utc.startsWith(day));
    const date=commonDay?day:euclid?"2023-12-30/31":frames[0].utc.slice(0,4);
    const inst=euclid?"Euclid VIS":({cfht:"CFHT",decam:"DECam",subaru:"Subaru"})[frames[0].site];
    make("b",head,date+" · "+inst);
    const mode=frames.length===1 ? tr("Single exposure","单次曝光") :
      fixed ? tr("Fixed sky","固定天区") : tr("Recentered","各自居中");
    make("span",head,mode+" · "+width+"″","muted small");
    const line=make("div",box,null,"film-row");
    const link = f => ROOT+(f.img||"img/p1574/frames/"+f.id+".png");
    const label = f => (commonDay?f.utc.slice(11,16):euclid?f.utc.slice(8,16).replace("T"," "):f.utc.slice(5,10))+" "+f.band;
    function plate(parent,f) {
      const tile=make("span",parent,null,"plate");
      const img=make("img",tile);
      img.loading="lazy"; img.src=link(f); img.alt=inst+" "+f.utc+" UTC "+f.band+" · "+f.id;
      const ring=make("i",tile);
      ring.style.left=f.marker[0]*100+"%"; ring.style.top=f.marker[1]*100+"%";
    }
    const buttons=frames.map((f,i)=>{
      const btn=make("button",line);
      btn.title=f.id+" · "+f.utc+" UTC";
      plate(btn,f);
      make("span",btn,label(f));
      btn.addEventListener("click",()=>open(i,false));
      return btn;
    });
    const actions=make("div",box,null,"film-actions");
    if (fixed) {
      const play=make("button",actions,tr("▶ Blink","▶ 闪烁播放"));
      play.addEventListener("click",()=>open(0,true));
    }
    function toggle(parent) {
      const button=make("button",parent);
      const update=()=>button.textContent=box.classList.contains("unmarked") ?
        tr("Show marks","显示标记"):tr("Hide marks","隐藏标记");
      button.onclick=()=>{box.classList.toggle("unmarked");update();};
      update();
      return update;
    }
    const reset=toggle(actions);
    make("small",actions,euclid?tr("Measured • UTC","实测位置 · UTC"):tr("Orbit B prediction • UTC","轨道 B 预报位置 · UTC"));
    function open(index,playing){
      const dlg=make("dialog",box,null,"frame-dialog");
      const top=make("div",dlg,null,"film-head");
      const heading=make("b",top,inst);
      const close=make("button",top,tr("Close ×","关闭 ×"));
      close.onclick=()=>dlg.close();
      const picture=make("div",dlg);
      const data=make("div",dlg,null,"small muted");
      const controls=make("div",dlg,null,"film-actions");
      let timer, play;
      function show(i) {
        index=(i+frames.length)%frames.length;
        const f=frames[index];
        heading.textContent=inst+" · "+(index+1)+" / "+frames.length;
        picture.replaceChildren(); plate(picture,f);
        picture.querySelector("img").loading="eager";
        data.textContent=f.utc.slice(0,19).replace("T"," ")+" UTC · "+f.band+" · "+f.id;
      }
      function run(active){
        clearInterval(timer);timer=null;
        if(active) timer=setInterval(()=>show(index+1),850);
        if(play)play.textContent=timer?tr("Pause","暂停"):tr("Blink","播放");
      }
      function step(delta){run(false);show(index+delta);}
      if(frames.length>1){
        make("button",controls,tr("Previous","上一张")).onclick=()=>step(-1);
        if(fixed){play=make("button",controls);play.onclick=()=>run(!timer);}
        make("button",controls,tr("Next","下一张")).onclick=()=>step(1);
      }
      toggle(controls);
      make("p",dlg,mode+" · "+width+"″ · "+(euclid?tr("Measured","实测位置"):tr("Predicted position only","标记仅为预报位置")),"small");
      dlg.addEventListener("keydown",e=>{
        if(e.key==="ArrowLeft")step(-1);
        if(e.key==="ArrowRight")step(1);
      });
      dlg.onclose=()=>{run(false);reset();dlg.remove();};
      dlg.onclick=e=>{if(e.target===dlg)dlg.close();};
      show(index);dlg.showModal();run(playing);
    }
  }
  load("sky").then(draw).catch(()=>get("skytrack").textContent=tr("Could not load sky track.","天球轨迹加载失败。"));
  load("nights").then(rows=>{
    const season=get("season"), scope=get("scope"), body=get("nights");
    const years=new Set(rows.map(r=>r.day.slice(0,4)));
    for(const year of years) season.add(new Option(year,year));
    function update(){
      body.replaceChildren();
      let used=0;
      const rank={used:0,lead:1,limited:2,gap:2};
      const ordered=get("ordering").value==="date"?rows:rows.slice().sort((a,b)=>rank[a.status]-rank[b.status]);
      const matching=ordered.filter(r=>r.day.startsWith(season.value) && (scope.value==="all" || scope.value===r.status));
      const yearsShown=new Set(matching.map(r=>r.day.slice(0,4)));
      const overview=!season.value;
      const table=body.closest("table");
      table.tHead.rows[0].hidden=overview;
      table.tHead.rows[1].hidden=!overview;
      get("back-log").hidden=overview;
      if(overview){
        for(const year of yearsShown){
          const group=matching.filter(r=>r.day.startsWith(year));
          const adopted=group.filter(r=>r.status==="used");
          const count=adopted.reduce((n,r)=>n+r.positions,0);
          used+=count;
          const lead=group.some(r=>r.status==="lead");
          const row=body.insertRow();
          row.className="night-"+(count?"used":lead?"lead":"limited");
          const button=make("button",row.insertCell(),year+" ›","year-button");
          button.onclick=()=>{season.value=year;update();get("record").scrollIntoView();get("back-log").focus({preventScroll:true});};
          const sources=[...new Set(group.map(r=>r.camera==="VIS"?"Euclid":r.camera))].join(" / ");
          const reasons=[...new Set(group.map(r=>r.reason[ZH?0:1]))];
          const brief=({
            2025:tr("Depth & coverage","深度与覆盖受限"),
            2024:tr("Extended residual","延展残差"),
            2023:tr("Discovery & parallax","发现与视差"),
            2020:tr("Four nights","四晚联合测位"),
            2019:tr("H200024 · November","11 月 H200024"),
            2018:tr("October position","10 月测位"),
            2017:tr("CFHT · two nights","CFHT 两晚检出"),
            2016:tr("Earliest adopted arc","最早采用"),
            2015:tr("Edges & background","边缘与背景干扰"),
            2014:tr("Short span / low S/N","时间短或信号弱"),
            2006:tr("Pixel & edge defects","异常像素与边缘"),
            2003:tr("Background & edges","背景与边缘干扰")
          })[year];
          const result=scope.value==="all" && brief?brief:reasons.length>1?tr("Multiple limitations","多项限制"):reasons[0];
          const mags=[...new Set((adopted.length?adopted:group).flatMap(r=>r.mag))];
          const brightness=year==="2020" && mags.length===4?"r* 24.05–24.40":
            year==="2023" && mags.length===3?"VIS 24.10–24.37 / r* 24.36":mags.join(" / ");
          for(const v of [sources,result,count,brightness,group.length]) row.insertCell().textContent=v||"—";
        }
      } else for(const r of matching){
        const row=body.insertRow();
        row.className="night-"+r.status;
        const link=make("a",row.insertCell(),r.day);
        link.href="#"+r.anchor;
        const xy=r.measured || r.prediction;
        const count=r.status==="used"?r.positions:0;
        used+=count;
        const kind=r.measured?tr("Measured","实测"):xy?tr("Predicted","预报"):"—";
        const source=({HSC:"Subaru HSC",VIS:"Euclid VIS"})[r.camera]||r.camera;
        const result=r.reason[ZH?0:1];
        const values=[source,result,count,r.mag.join(" / "),r.bands.join(" "),r.depth?.toFixed(2),
          xy?.[0].toFixed(5),xy?.[1].toFixed(5),kind];
        for(const v of values) row.insertCell().textContent=v||"—";
        const cell=row.insertCell();
        if(r.frames){
          const list=make("details",cell);
          make("summary",list,String(r.frames.length));
          for(const f of r.frames) make("div",list,f.join(" · "));
        } else cell.textContent="—";
      }
      get("count").textContent=body.rows.length+(overview?tr(" years · "," 个年份 · "):tr(" records · "," 条记录 · "))+used+tr(" adopted positions"," 个采用位置");
      body.closest(".nightlog").scrollTo(0,0);
    }
    get("back-log").onclick=()=>{
      const year=season.value;
      season.value="";
      update();
      [...body.querySelectorAll("button")].find(b=>b.textContent.startsWith(year))?.focus();
    };
    season.onchange=scope.onchange=get("ordering").onchange=update;
    update();
  }).catch(()=>get("count").textContent=tr("Log unavailable","记录未加载"));
  Promise.all([load("frames"),loadStamps()]).then(([sets,m])=>{
    sets.VIS={fixed:true,width:9.1,frames:m.epochs.map(f=>({
      img:f.img,id:f.obs,band:"VIS",utc:new Date((f.jd-2440587.5)*86400000).toISOString(),
      marker:[(f.px+.5)/m.stamp_px,1-(f.py+.5)/m.stamp_px]
    }))};
    document.querySelectorAll("[data-frames]").forEach(host=>{
      for(const key of host.dataset.frames.split(" ")) strip(host,key,sets[key]);
    });
  });
})();
