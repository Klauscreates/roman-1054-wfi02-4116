(() => {
  const id = key => document.getElementById(key);
  const canvas = id('sky'), ctx = canvas.getContext('2d');
  const nights = vista.nights, slider = id('night'), mask = id('guide');
  const stamp = document.createElement('canvas');
  stamp.width = stamp.height = 35;
  const tile = stamp.getContext('2d');
  const dateFormat = new Intl.DateTimeFormat('en-US', {month:'short',day:'numeric',year:'numeric',timeZone:'UTC'});
  slider.max = nights.length;
  slider.value = nights.findIndex(t => t.compact) + 1;
  function render() {
    const idx = Number(slider.value) - 1, n = nights[idx];
    const label = dateFormat.format(new Date(n.date+'T00:00:00Z'));
    const [a,b,c,d] = n.m, [x,y] = n.origin;
    for (let i=0; i<1225; ++i) {
      tile.fillStyle = vista.palette[parseInt(n.pixels.slice(i*2,i*2+2),16)];
      tile.fillRect(i%35,Math.floor(i/35),1,1);
    }
    ctx.save();
    ctx.fillStyle='#081422'; ctx.fillRect(0,0,690,690);
    ctx.translate(345,425);
    ctx.scale(690/7,-690/7);
    ctx.save();
    ctx.transform(a,c,b,d,x,y);
    ctx.imageSmoothingEnabled=false;
    ctx.drawImage(stamp,0,0);
    ctx.restore();
    function stroke(color) {
      ctx.strokeStyle='#091628';ctx.lineWidth=.064;ctx.stroke();
      ctx.strokeStyle=color;ctx.lineWidth=.038;ctx.stroke();
    }
    if (mask.checked) {
      ctx.beginPath();ctx.arc(0,0,.25,0,2*Math.PI);stroke('#5af1cf');
      ctx.setLineDash([.12,.07635]);
      ctx.beginPath();ctx.arc(...n.co,.25,0,2*Math.PI);stroke('#ffb363');
      ctx.setLineDash([]);
      const [u,v]=n.primary;
      ctx.beginPath();ctx.moveTo(u-.16,v);ctx.lineTo(u+.16,v);
      ctx.moveTo(u,v-.16);ctx.lineTo(u,v+.16);stroke('#fff');
    }
    ctx.restore();
    ctx.fillStyle='rgba(8,21,34,.85)';ctx.fillRect(16,616,168,54);
    ctx.fillStyle='white';ctx.fillRect(32,641,690/7,4);ctx.font='bold 25px system-ui';ctx.fillText('1″',142,651);
    id('date').textContent=label;
    id('seq').textContent='Night '+(idx+1)+' of '+nights.length+' · Chip '+n.chip;
    slider.setAttribute('aria-valuetext',label);
    const result = n.compact?'Compact peak at the fixed position':n.fixed?'Peak nearby, stricter check failed':'No peak within the fixed ring';
    id('result').textContent=result;
    id('result').className=n.compact?'mint':n.fixed?'gold':'';
    id('metrics').textContent='Nearest peak to each prediction · Fixed '+n.closest.toFixed(3)+'″ · Co-moving '+n.moving.toFixed(3)+'″';
    canvas.setAttribute('aria-label','VISTA infrared image on '+label+'. '+result+'.');
  }
  id('prev').onclick=()=>{slider.value=Number(slider.value)===1?nights.length:Number(slider.value)-1;render()};
  id('next').onclick=()=>{slider.value=Number(slider.value)%nights.length+1;render()};
  slider.addEventListener('input',render);mask.addEventListener('change',render);
  render();
})();
