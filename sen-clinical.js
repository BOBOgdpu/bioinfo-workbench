'use strict';

// Keep matrix positions throughout. Input durations are reported in unit,
// while the model always receives months and 1 denotes an observed death.
async function senClinical(samples, metadata, file = null, unit = 'auto', cohort = {}) {
  const months = {days: 12 / 365.25, months: 1, years: 12};
  if (unit !== 'auto' && !Object.hasOwn(months, unit)) {
    throw Error(lng('生存时间单位应为天、月或年。', 'Choose days, months or years for survival time.'));
  }
  const clean = value => String(value ?? '').trim();
  const missing = value => /^(?:|na|n\/a|nan|null|none|unknown|not (?:available|reported)|missing|[-.]|未知|缺失)$/i.test(clean(value));
  const key = value => clean(value).normalize('NFKC').toLowerCase().replace(/[\s.():_/-]+/g, ' ').trim();
  const number = value => {
    const raw = clean(value);
    if (!/^(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i.test(raw)) return null;
    return Number.isFinite(+raw) ? +raw : null;
  };
  const fields = (metadata || []).filter(f => f.values?.length === samples.length)
    .map(f => ({...f, key: key(f.label)}));
  // An ambiguous pair of columns must be resolved by a sample-keyed file.
  function field(pattern) {
    const matches = fields.filter(f => pattern.test(f.key));
    return matches.length === 1 ? matches[0] : null;
  }

  function durationUnit(word) {
    if (/^(days?|d|天|日)$/.test(word)) return 'days';
    if (/^(months?|mos?|月|个月)$/.test(word)) return 'months';
    if (/^(years?|yrs?|年)$/.test(word)) return 'years';
    return null;
  }

  function metadataEndpoint() {
    if (cohort.reason) return {reason: cohort.reason};
    if (cohort.custom) {
      const duration = field(/^time$/);
      const status = field(/^event$/);
      if (duration && status) {
        if (unit === 'auto') unit = 'months';
        return {
          times: Array.from(duration.values, number),
          events: Array.from(status.values, value => /^[01]$/.test(clean(value)) ? Number(value) : null),
          source: 'Uploaded sample metadata time / event'
        };
      }
    }
    const durations = [];
    for (const column of fields) {
      const parts = column.key.split(' ');
      const declared = durationUnit(parts.at(-1));
      if (declared) parts.pop();
      if (declared && parts.at(-1) === 'in') parts.pop();
      const label = parts.join(' ').replace('overall survival os', 'overall survival');
      if (/^(?:os|overall survival|survival|总生存期|总生存时间)(?: time| duration)?$/.test(label)) {
        // A bare "OS" is often a binary event paired with "OS.time".
        if (!declared && /^(?:os|survival)$/.test(label)) continue;
        durations.push({column, declared});
      }
    }
    if (durations.length > 1) return {reason: 'Multiple overall survival durations. Supply one time and event pair in a TSV.'};
    let duration = durations[0];
    // An event column may describe relapse or progression. Accept generic
    // events only when its label explicitly defines death as the positive code.
    const codedDeath = /^(?:(?:os|overall survival) )?(?:events?|status) (?:(?:death|dead|deceased) *= *1|1 *= *(?:death|dead|deceased))$/;
    const deathFields = fields.filter(f => codedDeath.test(f.key) ||
      /^(?:os|overall survival) (?:event|status|death)$|^(?:death|death event|death status|deceased|死亡状态)$/.test(f.key));
    if (deathFields.length > 1) return {reason: 'Multiple death status fields. Supply one time and event pair in a TSV.'};
    const event = deathFields[0]
      || field(/^(?:vital status|survival status|status at last follow up|生存状态)$/)
      || field(/^(?:outcome|status|os)$/);
    if (!event) {
      return {reason: 'No unambiguous overall survival time and death status pair in the sample metadata.'};
    }
    const binary = codedDeath.test(event.key) ||
      /^(?:(?:os|overall survival) (?:event|death)|death|death event|death status|deceased|死亡状态)$/.test(event.key);
    function status(input) {
      const text = clean(input).toLowerCase();
      if (/^(?:[01][ :]+)?(?:died|dead|death|deceased|死亡)$/.test(text)) return 1;
      if (/^(?:[01][ :]+)?(?:alive|living|censored|存活|生存|删失)$/.test(text)) return 0;
      if (binary && /^(?:1|yes|true)$/.test(text)) return 1;
      if (binary && /^(?:0|no|false)$/.test(text)) return 0;
      return null;
    }
    const events = Array.from(event.values, status);
    if (!duration) {
      // Separate follow-up columns require an independent vital status. A
      // missing death date alone is insufficient to identify censoring.
      const death = field(/^days to death$/);
      const follow = field(/^days to last follow ?up$/);
      if (!death || !follow) return {reason: 'No unambiguous overall survival duration in the sample metadata.'};
      const column = {
        label: death.label + ' / ' + follow.label,
        values: events.map((status, i) => status === 1 ? death.values[i] : follow.values[i])
      };
      duration = {column, declared: 'days'};
    }
    const {column, declared} = duration;
    if (declared && unit !== 'auto' && declared !== unit) {
      return {reason: 'The selected time unit conflicts with the overall survival field. Use the declared unit or auto.'};
    }
    unit = declared || unit;
    if (unit === 'auto') return {reason: 'The overall survival field lacks a time unit. Choose days, months or years.'};
    if (events.every(value => value === null)) {
      return {reason: 'The metadata does not identify which status means death. Supply event = 1 for death in a TSV.'};
    }
    const source = cohort.source || (cohort.custom ? 'Uploaded sample metadata' : 'GEO');
    return {times: Array.from(column.values, number), events, source: source + ' · ' + column.label + ' / ' + event.label};
  }

  function age(input) {
    const years = number(clean(input).replace(/\s*(?:years?|yrs?|岁)$/i, ''));
    return years !== null && years <= 125 ? years : null;
  }
  function grade(input) {
    if (/^[-.]/.test(clean(input))) return null;
    const label = key(input).replace(/^(?:who )?(?:grade|g)\s*/, '').replace(/级$/, '');
    const roman = ['i', 'ii', 'iii', 'iv'].indexOf(label);
    if (roman >= 0) return roman + 1;
    return /^[1-4]$/.test(label) ? +label : null;
  }
  function sex(input) {
    if (/^(?:male|m|男)$/i.test(clean(input))) return 1;
    if (/^(?:female|f|女)$/i.test(clean(input))) return 0;
    return null;
  }
  function response(input) {
    const value = clean(input).toLowerCase().replace(/[\s_-]+/g, ' ');
    if (/^(?:1|yes|responder|response|cr|pr|complete response|partial response|应答)$/.test(value)) return 1;
    if (/^(?:0|no|non ?responder|no response|sd|pd|stable disease|progressive disease|无应答)$/.test(value)) return 0;
    return null;
  }

  async function readTable() {
    const lines = (await file.text()).replace(/^\uFEFF/, '').split(/\r\n?|\n/);
    const split = line => line.split('\t').map(cell => clean(cell).replace(/^"(.*)"$/, '$1').trim());
    const header = split(lines.shift()).map(cell => cell.toLowerCase());
    if (!['sample', 'time', 'event'].every(name => header.includes(name))) {
      throw Error(lng('临床 TSV 须包含 sample、time 和 event 列。', 'Clinical TSV requires sample, time and event columns.'));
    }
    if (header.includes('') || new Set(header).size !== header.length) {
      throw Error(lng('临床 TSV 列名不得为空或重复。', 'Clinical TSV headers must be nonempty and unique.'));
    }
    const table = new Map();
    for (const [index, line] of lines.entries()) {
      if (!line.trim()) continue;
      const parts = split(line);
      const row = index + 2;
      if (parts.length !== header.length) {
        throw Error(lng('临床 TSV 第 ' + row + ' 行列数有误。', 'Wrong number of fields on clinical TSV line ' + row + '.'));
      }
      const record = Object.fromEntries(header.map((label, i) => [label, parts[i]]));
      const id = record.sample;
      if (!id || table.has(id)) {
        throw Error(lng('临床 TSV 第 ' + row + ' 行样本名缺失或重复。', 'Missing or duplicate sample on clinical TSV line ' + row + '.'));
      }
      if (!missing(record.time) && !(number(record.time) > 0)) {
        throw Error(lng('第 ' + row + ' 行 time 须为正数。', 'Expected a positive time on line ' + row + '.'));
      }
      if (!missing(record.event) && !/^[01]$/.test(record.event)) {
        throw Error(lng('第 ' + row + ' 行 event 须为 0（删失）或 1（死亡）。', 'Use event 0 for censoring or 1 for death on line ' + row + '.'));
      }
      if (!missing(record.ici_response) && response(record.ici_response) === null) {
        throw Error(lng('第 ' + row + ' 行 ici_response 须为 0（无应答）或 1（应答）。', 'Use ici_response 0 for nonresponse or 1 for response on line ' + row + '.'));
      }
      table.set(id, record);
    }
    if (cohort.tcga) {
      // OS is a patient outcome. A patient row and a tumor row (or two
      // aliquots) may coexist, but their known endpoint fields must agree.
      const byPatient = new Map();
      for (const i of eligible) {
        const id = samples[i].id;
        const patient = id.slice(0,12);
        const known = byPatient.get(patient) || {};
        for (const record of [table.get(patient), table.get(id)]) {
          if (!record) continue;
          if (/^TCGA-/i.test(record.patient) && record.patient.toUpperCase() !== patient) {
            throw Error(lng('临床表中的患者编号与样本条形码不符。', 'The clinical patient ID conflicts with the TCGA barcode. ')+id);
          }
          for (const label of ['time','event']) {
            if (missing(record[label])) continue;
            const value = number(record[label]);
            if (known[label] !== undefined && known[label] !== value) {
              throw Error(lng('同一患者的临床随访记录冲突，请核对后重试。', 'Conflicting survival records for the same participant. ')+patient+' · '+label);
            }
            known[label] = value;
          }
        }
        byPatient.set(patient,known);
      }
    }
    const matched = samples.map(sample => {
      const exact = table.get(clean(sample.id));
      if (!cohort.tcga || exact && !missing(exact.time) && !missing(exact.event)) return exact;
      return table.get(sample.id.slice(0,12)) || exact;
    });
    if (!eligible.some(i => matched[i])) throw Error(lng('临床 TSV 中没有与可用表达标本匹配的编号。', 'No clinical TSV record matches an eligible specimen.'));
    if (unit === 'auto') unit = 'months';
    return {
      times: matched.map(record => number(record?.time)),
      events: matched.map(record => number(record?.event)),
      source: 'Clinical TSV time / event',
      column: label => header.includes(label) ? matched.map(record => record?.[label]) : null
    };
  }

  // Prognosis is a participant-level outcome. Tissue type is defined by the
  // barcode, independently of editable group names and the ordering of rows.
  const eligible = samples.map((_, i) => i).filter(i =>
    !cohort.tcga || /^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z]?(?:-|$)/i.test(samples[i].id));
  const endpoint = file ? await readTable() : metadataEndpoint();
  const column = (label, pattern) => endpoint.column?.(label) || field(pattern)?.values || [];
  const patients = column('patient', /^(?:patient|subject|participant|donor)(?: id| number)?$/);
  const ages = column('age', /^age(?: at diag(?:nosis)?)?(?: in)?(?: years?| yrs?)?$/);
  const grades = column('grade', /^(?:who |tumor |histologic |histological )?grade$/);
  const sexes = column('sex', /^(?:sex|gender)$/);
  const therapy = '(?:ici|icb|immune checkpoint (?:inhibitors?|blockade)|anti pd ?l?1|anti ctla ?4)';
  const outcome = '(?:objective )?response';
  const ici = column('ici_response', new RegExp('^(?:' + therapy + ' ' + outcome + '|' + outcome + ' to ' + therapy + ')$'));

  // Select the first specimen with usable survival within each participant.
  // Retain a representative even when that participant lacks an endpoint.
  const representatives = new Map();
  const identifiable = new Set();
  const patientIds = samples.map((sample,i) => {
    if (cohort.tcga) return sample.id.slice(0,12).toUpperCase();
    return clean(missing(patients[i]) ? sample.participant : patients[i]);
  });
  eligible.forEach(index => {
    const sample = samples[index];
    const patient = patientIds[index];
    if (!missing(patient)) identifiable.add(index);
    const id = missing(patient) ? 'sample:' + sample.id : 'patient:' + clean(patient);
    const time = endpoint.times?.[index] * months[unit];
    const event = endpoint.events?.[index];
    const valid = Number.isFinite(time) && time > 0 && (event === 0 || event === 1);
    const previous = representatives.get(id);
    if (!previous || (!previous.valid && valid)) representatives.set(id, {index, time, event, valid});
  });
  const unique = [...representatives.values()].sort((a, b) => a.index - b.index);
  const usable = unique.filter(row => row.valid);
  const deaths = usable.filter(row => row.event === 1).length;
  let reason = endpoint.reason || '';
  if (!reason && (usable.length < 20 || deaths < 8)) {
    reason = 'Overall survival requires at least 20 subjects and 8 deaths. Found ' + usable.length + ' subjects and ' + deaths + ' deaths.';
  }
  const indices = (reason ? unique : usable).map(row => row.index);
  const retained = new Set(indices);
  const representativesByIndex = new Set(unique.map(row => row.index));
  const eligibleSet = new Set(eligible);
  const selection = samples.map((sample, i) => [
    sample.id, patientIds[i] || '', sample.group || '', retained.has(i),
    !eligibleSet.has(i) ? 'outside primary tumor cohort' :
      !representativesByIndex.has(i) ? 'repeat specimen' : retained.has(i) ? 'included' : 'invalid endpoint'
  ]);
  const clinical = {};
  const source = [endpoint.source || 'Sample metadata'];
  if (endpoint.source) source.push(unit === 'months' ? 'months' : unit + ' converted to months');
  for (const [name, values, parse] of [['age', ages, age], ['grade', grades, grade], ['sex', sexes, sex]]) {
    const aligned = indices.map(i => parse(values[i]));
    if (!aligned.length || !aligned.every(Number.isFinite)) continue;
    clinical[name] = aligned;
    source.push(name === 'sex' ? 'sex (male = 1, female = 0)' : name);
  }
  const responses = indices.map(i => response(ici[i]));
  if (responses.some(value => value !== null)) source.push('ICI objective response (response = 1)');
  return {
    indices, time: reason ? [] : usable.map(row => row.time),
    event: reason ? [] : usable.map(row => row.event),
    clinical, ici: responses, reason, source: source.join(', '), unit,
    selection, tissueExcluded: samples.length - eligible.length,
    duplicates: eligible.length - unique.length, invalid: unique.length - usable.length,
    identified: identifiable.size, retainedWithId: indices.filter(i => identifiable.has(i)).length,
    usableEndpoints: usable.length, observedDeaths: deaths, endpointResolved: !!endpoint.source
  };
}
