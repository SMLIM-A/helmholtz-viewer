"use strict";

// Solve the actual central-difference linear system A u = b via an
// orthonormal discrete sine transform. No continuum solution enters the solver.
function solveFDM(N, kL, p0) {
  const a = (kL / N) ** 2 - 2;
  const modes = new Float64Array(N);
  let minAbs = Infinity, maxAbs = 0;
  for (let m = 1; m < N; m++) {
    const theta = Math.PI * m / N;
    // Algebraically equivalent to a + 2 cos(theta), with less cancellation.
    const eigenvalue = (kL / N) ** 2 - 4 * Math.sin(theta / 2) ** 2;
    minAbs = Math.min(minAbs, Math.abs(eigenvalue));
    maxAbs = Math.max(maxAbs, Math.abs(eigenvalue));
    modes[m] = eigenvalue;
  }
  const rcond = minAbs / maxAbs;
  if (!Number.isFinite(rcond) || rcond < 1e-12)
    return { valid: false, rcond };
  const scaling = 2 / N;
  for (let m = 1; m < N; m++) {
    modes[m] = -p0 * scaling * Math.sin(Math.PI * m / N) / modes[m];
  }
  const values = new Float64Array(N + 1);
  values[0] = p0;
  for (let i = 1; i < N; i++) {
    let sum = 0;
    for (let m = 1; m < N; m++) sum += modes[m] * Math.sin(Math.PI * m * i / N);
    values[i] = sum;
  }
  let residualSq = 0;
  for (let i = 1; i < N; i++) residualSq += (values[i-1] + a * values[i] + values[i+1]) ** 2;
  return { valid: true, values, rcond, residual: Math.sqrt(residualSq) / Math.abs(p0) };
}
function relativeError(approx, reference) {
  let e = 0, n = 0;
  for(let i=0;i<approx.length;i++) {
    e += (approx[i]-reference[i])**2; n += reference[i]**2;
  }
  return Math.sqrt(e/n);
}
function simulate({f,L,c,p0,N}) {
  const k = 2*Math.PI*f*1000/c, kL = k*L/1000;
  const wavelength = c/f;
  const data = {f,L,c,p0,N,k,kL,wavelength,exact:null,fdm:null,fine:null,exactError:null,gridError:null,warnings:[]};
  const s = Math.sin(kL);
  if(Math.abs(s) < 1e-10) {
    data.warnings.push("Exact lossless resonance: sin(kL) = 0. A nonzero prescribed input pressure is incompatible with the right boundary. No finite continuous solution exists; change the frequency or length.");
    return data;
  }
  const exactAt = x => p0*Math.sin(kL*(1-x))/s;
  data.exact = Float64Array.from({length:N+1},(_,i)=>exactAt(i/N));
  data.exactCurve = Float64Array.from({length:Math.max(401,N+1)},(_,i)=>exactAt(i/(Math.max(401,N+1)-1)));
  data.fdm = solveFDM(N,kL,p0);
  data.fine = solveFDM(2*N,kL,p0);
  if(!data.fdm.valid) data.warnings.push("The FDM matrix is singular or numerically ill-conditioned at this grid size. The numerical solution is withheld.");
  else {
    data.exactError = relativeError(data.fdm.values,data.exact);
    if(data.fdm.rcond<1e-8) data.warnings.push("The FDM system is poorly conditioned. Small changes may produce large numerical errors.");
    if(data.fine.valid) {
      const matched = Float64Array.from({length:N+1},(_,i)=>data.fine.values[2*i]);
      data.gridError = relativeError(data.fdm.values,matched);
    } else data.warnings.push("The refined FDM matrix is singular or numerically ill-conditioned; grid comparison is unavailable.");
  }
  if(Math.abs(s)<0.05) data.warnings.push("Near acoustic resonance: the lossless response can be very large and sensitive to frequency and grid resolution.");
  if(wavelength/(L/N)<10) data.warnings.push("Fewer than 10 grid intervals per wavelength. Increase N to reduce numerical dispersion.");
  return data;
}

if (typeof module !== "undefined" && module.exports) module.exports={solveFDM,simulate,relativeError};

if(typeof document !== "undefined") {
  const $=id=>document.getElementById(id);
  const pkeys=["frequency","length","speed","pressure","grid"];
  const presets={low:[1,50,1500,1,100],mid:[5,50,1500,1,100],high:[80,100,1500,1,400],base:[40,50,1500,1,100]};
  let state, phase=0, playing=false, frame=0, start=0, startPhase=0;
  const canvas=$("plot"), ctx=canvas.getContext("2d");
  const read=()=>({f:+$("frequency").value,L:+$("length").value,c:+$("speed").value,p0:+$("pressure").value,N:+$("grid").value});
  function setStatus(id, statusId, value, limit, percent=true) {
    const v=$(id), status=$(statusId);
    if(value===null || !Number.isFinite(value)) {v.textContent="N/A";status.textContent="N/A";status.className="status";return;}
    v.textContent=percent?(100*value).toFixed(3)+"%":value.toExponential(2);
    const pass=value<limit;
    status.textContent=pass?"PASS":"FAIL";status.className="status "+(pass?"pass":"fail");
  }
  function update() {
    const p=read(); state=simulate(p);
    $("frequencyValue").textContent=p.f.toFixed(1)+" kHz";
    $("lengthValue").textContent=p.L+" mm";
    $("speedValue").textContent=p.c.toLocaleString("en-US")+" m/s";
    $("pressureValue").textContent=p.p0.toFixed(1)+" Pa";
    $("gridInfo").textContent="Δx = "+(p.L/p.N).toFixed(3)+" mm · "+(state.wavelength*p.N/p.L).toFixed(1)+" intervals/λ";
    $("wavelength").textContent=state.wavelength.toFixed(2);
    $("wavenumber").textContent=state.k.toFixed(2);
    $("dimensionless").textContent=state.kL.toFixed(2);
    $("regime").textContent=state.kL<0.5?"Low frequency":state.kL<=10?"Intermediate":"High frequency";
    $("warning").hidden=state.warnings.length===0;
    $("warning").textContent=state.warnings.join(" ");
    $("refineDesc").textContent=p.N+" vs. "+2*p.N+" intervals at matching nodes · < 2%";
    setStatus("exactError","exactStatus",state.exactError,.01);
    setStatus("gridError","gridStatus",state.gridError,.02);
    setStatus("residual","residualStatus",state.fdm?.valid?state.fdm.residual:null,1e-8,false);
    $("play").disabled=!state.exact && !state.fdm?.valid;
    if($("play").disabled) stop();
    document.querySelectorAll("[data-preset]").forEach(btn=>{
      const selected=presets[btn.dataset.preset].every((v,i)=>v===+$(pkeys[i]).value);
      btn.classList.toggle("active",selected);btn.setAttribute("aria-pressed",String(selected));
    });
    render();
  }
  function format(v) {return Math.abs(v)>=10000 || (Math.abs(v)>0&&Math.abs(v)<.01)?v.toExponential(1):Number(v.toPrecision(3)).toString();}
  function draw() {
    const {width,height}=canvas.getBoundingClientRect();
    if(width<1||height<1||!state)return;
    const dpr=Math.min(window.devicePixelRatio||1,2);
    if(canvas.width!==Math.round(width*dpr)||canvas.height!==Math.round(height*dpr)){canvas.width=Math.round(width*dpr);canvas.height=Math.round(height*dpr);}
    ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,width,height);
    const left=width<450?61:76,right=16,top=15,bottom=49,w=width-left-right,h=height-top-bottom;
    const numeric=state.fdm?.valid?state.fdm.values:null;
    const exact=$("showExact").checked?state.exactCurve:null;
    const curves=[numeric,exact].filter(Boolean);
    let max=state.p0;
    for(const arr of curves)for(const val of arr)max=Math.max(max,Math.abs(val));
    max*=1.1;
    const x=t=>left+w*t, y=v=>top+h/2-v*h/(2*max);
    ctx.font="12px system-ui";ctx.textBaseline="middle";
    for(let i=0;i<=4;i++){
      const t=i/4, yy=top+h*t, xx=x(t);
      ctx.strokeStyle="#dbe4eb";ctx.setLineDash([3,4]);ctx.beginPath();ctx.moveTo(left,yy);ctx.lineTo(left+w,yy);ctx.moveTo(xx,top);ctx.lineTo(xx,top+h);ctx.stroke();
      ctx.setLineDash([]);ctx.fillStyle="#53697c";ctx.textAlign="right";ctx.fillText(format(max*(1-2*t)),left-8,yy);ctx.textAlign="center";ctx.fillText(format(state.L*t),xx,top+h+17);
    }
    ctx.strokeStyle="#8da4b6";ctx.beginPath();ctx.moveTo(left,top);ctx.lineTo(left,top+h);ctx.lineTo(left+w,top+h);ctx.stroke();
    ctx.fillStyle="#263e51";ctx.textAlign="center";ctx.fillText("Position, x (mm)",left+w/2,height-10);ctx.save();ctx.translate(13,top+h/2);ctx.rotate(-Math.PI/2);ctx.fillText("Pressure, p (Pa)",0,0);ctx.restore();
    if(!curves.length) {ctx.fillStyle="#7a5528";ctx.fillText("No valid solution to display",left+w/2,top+h/2);return;}
    const factor=Math.cos(phase*Math.PI/180);
    function curve(arr,color,dash,lineWidth) {
      if(!arr)return;
      ctx.strokeStyle=color;ctx.lineWidth=lineWidth;ctx.setLineDash(dash);ctx.beginPath();
      for(let i=0;i<arr.length;i++){const xx=x(i/(arr.length-1)),yy=y(arr[i]*factor);if(i===0)ctx.moveTo(xx,yy);else ctx.lineTo(xx,yy);}
      ctx.stroke();ctx.setLineDash([]);ctx.lineWidth=1;
    }
    curve(numeric,"#087f8c",[],2.7);curve(exact,"#d47430",[6,4],1.7);
  }
  function render(){if(!state)return;$("phase").value=phase;$("time").textContent=(phase/360*1000/state.f).toFixed(2)+" μs";$("cycleInfo").textContent="Physical period: "+(1000/state.f).toFixed(2)+" μs. Playback is slowed to 2 seconds per cycle.";draw();}
  function stop(){playing=false;cancelAnimationFrame(frame);$("play").textContent="▶ Play";}
  function tick(t){if(!playing)return;phase=(startPhase+(t-start)*360/2000)%360;render();frame=requestAnimationFrame(tick);}
  function applyPreset(key){presets[key].forEach((v,i)=>{$(pkeys[i]).value=v;});stop();phase=0;update();}
  pkeys.forEach(id=>$(id).addEventListener("input",update));
  document.querySelectorAll("[data-preset]").forEach(btn=>btn.addEventListener("click",()=>applyPreset(btn.dataset.preset)));
  $("reset").addEventListener("click",()=>applyPreset("base"));
  $("showExact").addEventListener("change",draw);
  $("phase").addEventListener("input",()=>{stop();phase=+$("phase").value;render();});
  $("phaseReset").addEventListener("click",()=>{stop();phase=0;render();});
  $("play").addEventListener("click",()=>{if(playing){stop();return;}playing=true;start=performance.now();startPhase=phase;$("play").textContent="❚❚ Pause";frame=requestAnimationFrame(tick);});
  new ResizeObserver(draw).observe(canvas);
  update();
}
