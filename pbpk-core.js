/* ============================================================
 * pbpk-core.js — AI-PBPK Lab 共享计算内核 v0.3
 * 双端共用：浏览器 <script src="pbpk-core.js">（挂 globalThis.PBPK）
 *          微信小程序 / Node 通过 module.exports 加载
 * 无 DOM / 无网络依赖，纯计算。UI 与数据拉取由各端自理。
 *
 * v0.3 相对 v0.2 的模型升级（每项均有文献依据，见下方引文）：
 *   [结构] 新增肺腔室（出肺血 C_art = C_lung/Kp_lung），不再假设 C_art = C_ven
 *   [结构] 新增肠壁首过 Fg（口服 F = Fg × Fh，v0.2 仅肝首过导致 F 偏高）
 *   [结构] 新增肾清除项 CLr（咪达唑仑 <1%，仅保留结构完整性）
 *   [参数] 组织血流改用 ICRP 89 Table 2.40 百分比推导（脑 12%、肾 19%、肠 14% 等）
 *   [参数] 疾病缩放改用 Johnson 2010 原值（CP-A/B/C 的 Qpv/Qha/CLint/肝重/Qcc/肠 CYP3A4）
 *   [参数] CLint 默认值由 Pentikäinen 1989 健康人 CL 标定（5.63 mL/min/kg → 23.6 L/h）
 *   [纠正] 肝硬化 fup 缩放改为 1.0（Pentikäinen 原文：蛋白结合不变，AAG 抵消白蛋白下降）
 *   [校验] 新增 validate()：预测 vs 文献观测（Pentikäinen 1989 / Chalasani 2001）
 *   [工具] 新增 calibrateLogP()：按观测 Vss 反标定 logP（PBPK 标定工作流演示）
 *
 * 引文（全部经核查）：
 *   [RR1] Rodgers T, Leahy D, Rowland M. J Pharm Sci 2005;94(6):1259-1276.
 *         doi:10.1002/jps.20322（中强碱通路 pKa≥7，本版未实现）
 *   [RR2] Rodgers T, Rowland M. J Pharm Sci 2006;95(6):1238-1257.
 *         doi:10.1002/jps.20502（弱碱/酸/中性通路，本版实现）
 *   [JH10] Johnson TN, Boussery K, Rowland-Yeo K, Tucker GT, Rostami-Hodjegan A.
 *         Clin Pharmacokinet 2010;49(3):189-206. doi:10.2165/11318160-000000000-00000
 *   [PK89] Pentikäinen PJ, Välisalmi L, Himberg JJ, Crevoisier C.
 *         J Clin Pharmacol 1989;29(3):272-277. doi:10.1002/j.1552-4604.1989.tb03327.x
 *         （PMID 2723115；IV 7.5 mg / PO 15 mg，7 肝硬化 vs 7 健康）
 *   [CH01] Chalasani N, et al. Hepatology 2001;34(6):1103-1108.
 *         doi:10.1053/jhep.2001.29306（PMID 11731998；健康 CL 0.42 L/h/kg，Fg 0.42）
 *   [ICRP89] ICRP Publication 89 (2002), Table 2.40（成人器官血流百分比）
 *   组织组成表：RR 原表值，经 BioGears 开源引擎转引并交叉核对；
 *   肝/肾 fNP 取 RR2006 Table 1 原值（0.0238/0.0240，修正 BioGears 酸性磷脂列错位）。
 * ============================================================ */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) { module.exports = factory(); }
  else { root.PBPK = factory(); }
})(typeof globalThis !== 'undefined' ? globalThis : this, function () {
  'use strict';

  /* ============ 1. 参数数据库 ============ */
  const DB = {
    version: '0.3',
    drug: {
      name: 'Midazolam', cn: '咪达唑仑',
      cid: 4192, drugbank: 'DB00683',
      MW: 325.77, logP: 3.89, pKa: 6.2, type: 'base',
      fup: 0.03, fupRange: [0.02, 0.05],
      CLint: 1100, CLintRange: [800, 1600],
      ka: 1.5, kaRange: [1.0, 2.5],
      Fg: 0.52, FgRange: [0.30, 0.85],
      CLr: 0.0,
      enzyme: 'CYP3A4', protein: '白蛋白 + α1-酸性糖蛋白',
      notes: '高提取率药物；健康人口服 F≈0.38（Pentikäinen 1989）'
    },
    rrTissue: {
      liver:  { fEW: 0.161, fIW: 0.573, fNL: 0.014,  fNP: 0.0238, alb: 0.086, lipo: 0.161 },
      kidney: { fEW: 0.273, fIW: 0.483, fNL: 0.012,  fNP: 0.0240, alb: 0.130, lipo: 0.137 },
      brain:  { fEW: 0.162, fIW: 0.620, fNL: 0.039,  fNP: 0.0015, alb: 0.048, lipo: 0.041 },
      heart:  { fEW: 0.320, fIW: 0.456, fNL: 0.014,  fNP: 0.0111, alb: 0.157, lipo: 0.160 },
      muscle: { fEW: 0.118, fIW: 0.630, fNL: 0.010,  fNP: 0.0072, alb: 0.064, lipo: 0.059 },
      fat:    { fEW: 0.135, fIW: 0.017, fNL: 0.853,  fNP: 0.0016, alb: 0.049, lipo: 0.068 },
      skin:   { fEW: 0.382, fIW: 0.291, fNL: 0.060,  fNP: 0.0044, alb: 0.277, lipo: 0.096 },
      gut:    { fEW: 0.282, fIW: 0.475, fNL: 0.038,  fNP: 0.0125, alb: 0.158, lipo: 0.0141 },
      spleen: { fEW: 0.207, fIW: 0.579, fNL: 0.0077, fNP: 0.0113, alb: 0.097, lipo: 0.207 },
      lung:   { fEW: 0.336, fIW: 0.446, fNL: 0.022,  fNP: 0.0128, alb: 0.212, lipo: 0.168 },
      other:  { fEW: 0.118, fIW: 0.630, fNL: 0.010,  fNP: 0.0072, alb: 0.064, lipo: 0.059 }
    },
    plasma: { fNL: 0.0023, fNP: 0.0013 },
    pH: { IW: 7.0, plasma: 7.4 },
    phys: {
      Qcc: 390,
      flowPct: { brain: 12, kidney: 19, heart: 4, muscle: 17, fat: 5, skin: 5,
                 gut: 14, spleen: 3, liverHA: 6.5, other: 14.5 },
      Vven: 4.0, Vlung: 1.0,
      tissues: {
        liver:  { V: 1.8,  label: '肝（含门静脉）' },
        kidney: { V: 0.31, label: '肾' },
        brain:  { V: 1.45, label: '脑' },
        heart:  { V: 0.33, label: '心' },
        muscle: { V: 29.0, label: '肌肉' },
        fat:    { V: 14.5, label: '脂肪' },
        skin:   { V: 3.3,  label: '皮肤' },
        gut:    { V: 1.0,  label: '肠' },
        spleen: { V: 0.15, label: '脾' },
        other:  { V: 7.0,  label: '其他组织' }
      }
    },
    disease: {
      healthy: { label: '健康成人',   Qpv: 1.00, Qha: 1.00, CLint: 1.00, Vliv: 1.00, Qcc: 1.00, gutAb: 1.00, fup: 1.00 },
      cpa:     { label: 'Child-Pugh A', Qpv: 0.91, Qha: 1.40, CLint: 0.59, Vliv: 0.81, Qcc: 1.16, gutAb: 0.84, fup: 1.00 },
      cpb:     { label: 'Child-Pugh B', Qpv: 0.63, Qha: 1.62, CLint: 0.39, Vliv: 0.65, Qcc: 1.32, gutAb: 0.57, fup: 1.00 },
      cpc:     { label: 'Child-Pugh C', Qpv: 0.55, Qha: 1.91, CLint: 0.25, Vliv: 0.53, Qcc: 1.40, gutAb: 0.35, fup: 1.00 }
    },
    validation: [
      { group: 'healthy', source: 'Pentikäinen 1989', metric: 'CL', value: 23.6, unit: 'L/h', note: '5.63 mL/min/kg × 70 kg' },
      { group: 'healthy', source: 'Pentikäinen 1989', metric: 'F',  value: 38,   unit: '%',   note: '口服 15 mg 组' },
      { group: 'healthy', source: 'Pentikäinen 1989', metric: 't½', value: 3.80, unit: 'h',   note: 'IV 组' },
      { group: 'healthy', source: 'Chalasani 2001',   metric: 'CL', value: 29.4, unit: 'L/h', note: '0.42 L/h/kg × 70 kg' },
      { group: 'healthy', source: 'Chalasani 2001',   metric: 'Fg', value: 0.42, unit: '—',   note: '肠壁存活分数 ±0.15' },
      { group: 'cpb',     source: 'Pentikäinen 1989', metric: 'CL', value: 14.0, unit: 'L/h', note: '3.34 mL/min/kg × 70 kg' },
      { group: 'cpb',     source: 'Pentikäinen 1989', metric: 'F',  value: 76,   unit: '%',   note: '与 Chalasani 0.27 冲突，见说明' },
      { group: 'cpb',     source: 'Pentikäinen 1989', metric: 't½', value: 7.36, unit: 'h',   note: '' },
      { group: 'cpb',     source: 'Chalasani 2001',   metric: 'CL', value: 14.0, unit: 'L/h', note: '0.20 L/h/kg × 70 kg' },
      { group: 'cpb',     source: 'Chalasani 2001',   metric: 'F',  value: 27,   unit: '%',   note: '±14%，与 Pentikäinen 冲突' }
    ],
    vssTarget: 1.4
  };

  const TISSUES = Object.keys(DB.phys.tissues);
  const KPT = Object.keys(DB.rrTissue);

  /* ============ 2. Rodgers & Rowland Kp（弱碱/酸/中性通路） ============ */
  function predictKpRR(p) {
    const logP = p.logP, fup = p.fup, pKa = p.pKa, type = p.type || 'base';
    const P = Math.pow(10, logP);
    const P_fat = Math.pow(10, 1.115 * logP - 1.35);
    const pH_IW = DB.pH.IW, pH_p = DB.pH.plasma;
    let X, Y;
    if (type === 'acid') {
      X = 1 + Math.pow(10, pH_IW - pKa);
      Y = 1 + Math.pow(10, pH_p - pKa);
    } else if (type === 'neutral') {
      X = 1; Y = 1;
    } else {
      X = 1 + Math.pow(10, pKa - pH_IW);
      Y = 1 + Math.pow(10, pKa - pH_p);
    }
    const bracket = 1 / fup - 1 - P * DB.plasma.fNL - (0.3 * P + 0.7) * DB.plasma.fNP;
    const out = {};
    for (const t of KPT) {
      const c = DB.rrTissue[t];
      const Pt = (t === 'fat') ? P_fat : P;
      const water = c.fEW + X * c.fIW / Y;
      const lipid = (Pt * c.fNL + (0.3 * Pt + 0.7) * c.fNP) / Y;
      const prot = bracket * (type === 'neutral' ? c.lipo : c.alb);
      out[t] = fup * (water + lipid + prot);
    }
    return out;
  }

  /* ============ 3. v0.1 经验式（对照法） ============ */
  function predictKpEmpirical(logP, fup) {
    const coef = { liver: [1.5, 0.25], kidney: [1.8, 0.30], brain: [0.9, 0.15],
      heart: [1.6, 0.23], muscle: [1.0, 0.13], fat: [0.5, 1.67],
      skin: [1.0, 0.13], gut: [1.6, 0.23], spleen: [1.3, 0.18],
      lung: [1.2, 0.20], other: [1.0, 0.13] };
    const out = {};
    for (const t of KPT) {
      let kp = (coef[t][0] + coef[t][1] * logP) * Math.pow(0.03 / fup, 0.15);
      out[t] = Math.min(20, Math.max(0.2, kp));
    }
    return out;
  }

  /* ============ 4. 生理派生量（按疾病缩放） ============ */
  function physiologies(diseaseKey) {
    const dis = DB.disease[diseaseKey];
    const pct = DB.phys.flowPct, Qcc0 = DB.phys.Qcc;
    const sx = diseaseKey === 'healthy' ? 1 : dis.Qcc;
    const Q = {
      brain:  pct.brain  / 100 * Qcc0 * sx,
      kidney: pct.kidney / 100 * Qcc0 * sx,
      heart:  pct.heart  / 100 * Qcc0 * sx,
      muscle: pct.muscle / 100 * Qcc0 * sx,
      fat:    pct.fat    / 100 * Qcc0 * sx,
      skin:   pct.skin   / 100 * Qcc0 * sx,
      other:  pct.other  / 100 * Qcc0 * sx,
      gut:    pct.gut    / 100 * Qcc0 * dis.Qpv,
      spleen: pct.spleen / 100 * Qcc0 * dis.Qpv,
      liverHA: pct.liverHA / 100 * Qcc0 * dis.Qha
    };
    Q.liver = Q.liverHA + Q.gut + Q.spleen;
    Q.total = Q.liver + Q.brain + Q.kidney + Q.heart + Q.muscle + Q.fat + Q.skin + Q.other;
    const V = {};
    for (const t of TISSUES) V[t] = DB.phys.tissues[t].V;
    V.liver = V.liver * dis.Vliv;
    return { Q, V, dis };
  }

  /* ============ 5. PBPK 求解器（RK4，14 状态） ============
   * 状态: [A_depot, C_liver, C_kidney, C_brain, C_heart, C_muscle, C_fat,
   *        C_skin, C_gut, C_spleen, C_other, C_lung, C_ven, A_elim]
   * 肺: V_lung·dC_lung/dt = Q_tot·(C_ven − C_lung/Kp_lung)，C_art = C_lung/Kp_lung
   * 口服: ka·A_depot·Fg 进入肠组织，×(1−Fg) 计入首过消除
   * 肝消除 = fup·CLint·C_liv/Kp_liv；肾清除 = CLr·C_art
   */
  function simulate(cfg) {
    const { Q, V, dis } = physiologies(cfg.disease);
    const fup = cfg.fup * dis.fup;
    const CLint = cfg.CLint * dis.CLint;
    const CLr = cfg.CLr || 0;
    const Kp = cfg.Kp, ka = cfg.ka, Fg = cfg.Fg;
    const IX = { liver: 1, kidney: 2, brain: 3, heart: 4, muscle: 5, fat: 6,
                 skin: 7, gut: 8, spleen: 9, other: 10, lung: 11, ven: 12, elim: 13 };
    const PERIPH = ['kidney', 'brain', 'heart', 'muscle', 'fat', 'skin', 'other'];
    const N = 14;
    let y = new Array(N).fill(0);
    if (cfg.route === 'oral') y[0] = cfg.dose;
    if (cfg.route === 'iv') y[IX.ven] = cfg.dose / DB.phys.Vven;

    function deriv(y) {
      const Cart = y[IX.lung] / Kp.lung;
      const dy = new Array(N).fill(0);
      const absRate = ka * y[0];
      dy[0] = -absRate;
      for (const t of PERIPH) {
        dy[IX[t]] = Q[t] * (Cart - y[IX[t]] / Kp[t]) / V[t];
      }
      dy[IX.gut] = (Q.gut * (Cart - y[IX.gut] / Kp.gut) + absRate * Fg) / V.gut;
      dy[IX.spleen] = Q.spleen * (Cart - y[IX.spleen] / Kp.spleen) / V.spleen;
      const inRate = Q.liverHA * Cart
        + Q.gut * (y[IX.gut] / Kp.gut)
        + Q.spleen * (y[IX.spleen] / Kp.spleen);
      const outRate = Q.liver * (y[IX.liver] / Kp.liver);
      const elimHep = fup * CLint * (y[IX.liver] / Kp.liver);
      dy[IX.liver] = (inRate - outRate - elimHep) / V.liver;
      let ret = outRate;
      for (const t of PERIPH) ret += Q[t] * (y[IX[t]] / Kp[t]);
      dy[IX.ven] = (ret - Q.total * y[IX.ven]) / DB.phys.Vven;
      dy[IX.lung] = Q.total * (y[IX.ven] - y[IX.lung] / Kp.lung) / DB.phys.Vlung;
      dy[IX.elim] = elimHep + CLr * Cart + absRate * (1 - Fg);
      return dy;
    }

    const dt = 0.002;
    const tEnd = cfg.tEnd || 24;
    const n = Math.round(tEnd / dt);
    const times = new Array(n + 1);
    const conc = new Array(n + 1);
    for (let i = 0; i <= n; i++) {
      times[i] = i * dt;
      // 量纲：内部量 mg、体积 L → 浓度 mg/L；×1000 换算为 ng/mL（= µg/L）输出
      conc[i] = y[IX.ven] * 1000;
      if (i === n) break;
      const k1 = deriv(y);
      const y2 = y.map((v, j) => v + dt / 2 * k1[j]);
      const k2 = deriv(y2);
      const y3 = y.map((v, j) => v + dt / 2 * k2[j]);
      const k3 = deriv(y3);
      const y4 = y.map((v, j) => v + dt * k3[j]);
      const k4 = deriv(y4);
      y = y.map((v, j) => v + dt / 6 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]));
    }
    let massTissue = 0;
    for (const t of TISSUES) massTissue += y[IX[t]] * V[t];
    massTissue += y[IX.lung] * DB.phys.Vlung;
    const massRec = (y[0] + massTissue + y[IX.ven] * DB.phys.Vven + y[IX.elim]) / cfg.dose;
    return { times, conc, massRecovery: massRec, A_elim: y[IX.elim] };
  }

  /* ============ 6. PK 指标 ============ */
  function pkMetrics(times, conc) {
    let cmax = 0, tmax = 0;
    for (let i = 0; i < conc.length; i++) {
      if (conc[i] > cmax) { cmax = conc[i]; tmax = times[i]; }
    }
    let auc = 0;
    for (let i = 1; i < times.length; i++) {
      auc += (conc[i] + conc[i - 1]) / 2 * (times[i] - times[i - 1]);
    }
    // 终末相回归：统一取时间窗的后半段（与验证页 48 h 模拟同一口径）。
    // 返回 λz、R² 与 AUC0-inf（梯形积分 + C(tEnd)/λz 外推）。
    const tHalf = times[Math.floor(times.length / 2)];
    const pts = [];
    for (let i = 0; i < times.length; i++) {
      if (times[i] >= tHalf && conc[i] > 0.05) pts.push([times[i], Math.log(conc[i])]);
    }
    let thalf = NaN, lamZ = NaN, r2 = NaN, aucInf = NaN;
    if (pts.length > 5) {
      const n = pts.length;
      let sx = 0, sy = 0, sxx = 0, sxy = 0;
      for (const [x, yy] of pts) { sx += x; sy += yy; sxx += x * x; sxy += x * yy; }
      const denom = n * sxx - sx * sx;
      const slope = (n * sxy - sx * sy) / denom;
      if (slope < 0) {
        lamZ = -slope;
        thalf = Math.LN2 / lamZ;
        const ybar = sy / n;
        let ssTot = 0, ssRes = 0;
        for (const [x, yy] of pts) {
          const fit = (sy - slope * sx) / n + slope * x;
          ssTot += (yy - ybar) * (yy - ybar);
          ssRes += (yy - fit) * (yy - fit);
        }
        r2 = ssTot > 0 ? 1 - ssRes / ssTot : NaN;
        const cEnd = conc[conc.length - 1];
        if (isFinite(cEnd) && cEnd > 0) aucInf = auc + cEnd / lamZ;
      }
    }
    return { cmax, tmax, auc, aucInf, thalf, lamZ, r2 };
  }

  /* ============ 7. 分布容积（来自 Kp） ============ */
  function vssFromKp(Kp) {
    let v = DB.phys.Vven;
    for (const t of TISSUES) v += Kp[t] * DB.phys.tissues[t].V;
    v += Kp.lung * DB.phys.Vlung;
    return v;
  }

  /* ============ 8. 验证：预测 vs 文献观测 ============ */
  function validate(param) {
    const kpFor = p => p.method === 'empirical'
      ? predictKpEmpirical(p.logP, p.fup) : predictKpRR(p);
    const Kp = kpFor(param);
    const vss = vssFromKp(Kp);
    const pred = {};
    for (const key of ['healthy', 'cpb']) {
      const { Q, V, dis } = physiologies(key);
      const fup = param.fup * dis.fup;
      const CLint = param.CLint * dis.CLint;
      const CLh = Q.liver * fup * CLint / (Q.liver + fup * CLint);
      const CLtot = CLh + (param.CLr || 0);
      const Fh = 1 - CLh / Q.liver;
      const Egt = 1 - param.Fg;
      const CLintGut0 = Egt * Q.gut / (fup * (1 - Egt));
      const CLintGut = CLintGut0 * dis.gutAb;
      const Fg = 1 - fup * CLintGut / (Q.gut + fup * CLintGut);
      pred[key] = { CL: CLtot, F: Fg * Fh * 100, Fg, Fh, CLintGut: CLintGut };
    }
    for (const key of ['healthy', 'cpb']) {
      const s = simulate({ dose: 5, route: 'iv', disease: key, Kp,
        fup: param.fup, CLint: param.CLint, ka: param.ka, Fg: param.Fg,
        CLr: param.CLr || 0, tEnd: 48 });
      pred[key]['t½'] = pkMetrics(s.times, s.conc).thalf;
    }
    const table = DB.validation.map(v => {
      const pv = pred[v.group][v.metric];
      const fold = (isFinite(pv) && pv > 0) ? pv / v.value : NaN;
      return { ...v, pred: pv, fold };
    });
    return { pred, table, vss, vssPerKg: vss / 70 };
  }

  /* ============ 9. 按观测 Vss 反标定 logP（二分，单调） ============ */
  function calibrateLogP(param, vssTargetLkg) {
    const target = (vssTargetLkg || DB.vssTarget) * 70;
    const f = x => vssFromKp(predictKpRR({ logP: x, fup: param.fup, pKa: param.pKa, type: 'base' }));
    let lo = 1, hi = 5;
    if (f(hi) < target) return { logP: hi, vss: f(hi), converged: false };
    if (f(lo) > target) return { logP: lo, vss: f(lo), converged: false };
    for (let i = 0; i < 40; i++) {
      const mid = (lo + hi) / 2;
      if (f(mid) < target) lo = mid; else hi = mid;
    }
    const logP = (lo + hi) / 2;
    return { logP, vss: f(logP), converged: true };
  }

  /* ============ 10. 敏感性分析 ============ */
  function sensitivity(param, opts) {
    const dose = (opts && opts.dose) || 2;
    const tEnd = (opts && opts.tEnd) || 24;
    const kpFor = p => p.method === 'empirical'
      ? predictKpEmpirical(p.logP, p.fup) : predictKpRR(p);
    function runAUC(p, scaleOverride) {
      const Kp = p.KpDirect || kpFor(p);
      const saved = JSON.parse(JSON.stringify(DB.disease.healthy));
      if (scaleOverride) DB.disease.healthy[scaleOverride.key] = scaleOverride.val;
      try {
        const sim = simulate({ dose, route: 'oral', disease: 'healthy',
          Kp, fup: p.fup, CLint: p.CLint, ka: p.ka, Fg: p.Fg, CLr: p.CLr || 0, tEnd });
        return pkMetrics(sim.times, sim.conc).auc;
      } finally {
        DB.disease.healthy = saved;
      }
    }
    const baseAUC = runAUC(param);
    const variants = [
      { key: 'logP',  label: 'logP → Kp 全组织' },
      { key: 'pKa',   label: 'pKa（离子化）' },
      { key: 'fup',   label: 'fup 游离分数' },
      { key: 'CLint', label: 'CLint 肝固有清除' },
      { key: 'Fg',    label: 'Fg 肠壁存活分数' },
      { key: 'ka',    label: 'ka 吸收速率' },
      { key: 'Qpv',   label: 'Qpv 门静脉血流（疾病缩放）' },
      { key: 'Qha',   label: 'Qha 肝动脉血流（疾病缩放）' },
      { key: 'Vliv',  label: 'Vliv 肝体积（疾病缩放）' },
      { key: 'Kp_liver', label: 'Kp 肝单独' }
    ];
    const out = [];
    const KpBase = kpFor(param);
    for (const v of variants) {
      let lo, hi;
      if (v.key === 'Qpv' || v.key === 'Qha' || v.key === 'Vliv') {
        lo = runAUC(param, { key: v.key, val: 0.8 });
        hi = runAUC(param, { key: v.key, val: 1.2 });
      } else if (v.key === 'Kp_liver') {
        lo = runAUC({ ...param, KpDirect: { ...KpBase, liver: KpBase.liver * 0.8 } });
        hi = runAUC({ ...param, KpDirect: { ...KpBase, liver: KpBase.liver * 1.2 } });
      } else {
        lo = runAUC({ ...param, [v.key]: param[v.key] * 0.8 });
        hi = runAUC({ ...param, [v.key]: param[v.key] * 1.2 });
      }
      out.push({ label: v.label, lo: (lo - baseAUC) / baseAUC * 100,
                 hi: (hi - baseAUC) / baseAUC * 100 });
    }
    out.sort((a, b) => Math.max(Math.abs(b.lo), Math.abs(b.hi)) -
                     Math.max(Math.abs(a.lo), Math.abs(a.hi)));
    return { baseAUC, out };
  }

  return {
    DB, TISSUES, KPT,
    predictKpRR, predictKpEmpirical, physiologies,
    simulate, pkMetrics, vssFromKp, validate, calibrateLogP, sensitivity,
    version: DB.version
  };
});
