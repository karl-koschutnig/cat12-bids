function out = cat_io_BIDSquery(bidsdir, opt)
%cat_io_BIDSquery. Query a raw BIDS dataset for anatomical input files.
%
% ADD-ON (not part of upstream CAT12).
% ----------------------------------------------------------------------
% Upstream CAT12 is BIDS-aware only on the *output* side: cat_io_BIDS.m
% reverse-engineers sub-/ses-/anat entities from the paths of files that
% the user selected by hand, and uses them to place the derivatives.
% There is no way to point CAT12 at a BIDS dataset root and let it collect
% the input itself (cat_batch_bids.sh does this for exactly one subject
% with one hard-coded glob).
%
% This function adds that missing input layer. It is completely
% self-contained: it does not modify or depend on any upstream CAT12
% preprocessing code, and it emits ordinary absolute file paths, so the
% existing output-side BIDS logic in cat_io_BIDS.m keeps working unchanged.
% ----------------------------------------------------------------------
%
%   out = cat_io_BIDSquery(bidsdir, opt)
%
%   bidsdir           .. root of the raw BIDS dataset (the directory that
%                        contains the sub-* directories)
%
%   opt               .. query options (all optional)
%    .suffix          .. BIDS suffix / modality, char or cellstr
%                        (default 'T1w'; e.g. {'T1w','T2w'})
%    .sub             .. participant filter, cellstr of labels with or
%                        without the 'sub-' prefix ({} = all)
%    .ses             .. session filter, cellstr of labels with or without
%                        the 'ses-' prefix ({} = all)
%    .acq             .. regexp on the acq- entity ('' = any)
%    .run             .. regexp on the run- entity ('' = any)
%    .tsvfilter       .. participants.tsv filter, see below ('' = off)
%    .sesorder        .. manual chronological session order, see below
%                        ('' = auto-detect)
%    .verb            .. 0-quiet, 1-summary (default), 2-detailed
%
%   .tsvfilter is a char expression of the form  "column op value", e.g.
%       'group == patient'    'age >= 18'    'sex ~= M'
%   Supported operators: == ~= != > >= < <= . Numeric comparison is used
%   when both sides parse as numbers, otherwise a case-insensitive string
%   comparison. Subjects missing from participants.tsv are reported and
%   excluded.
%
%   .sesorder resolves the chronological order of session labels for the
%   timepoint grouping (see .timepointgroups below). BIDS session labels
%   are arbitrary strings (e.g. "pre"/"post"), so this cannot always be
%   inferred:
%     - if every session label in a group of subjects reduces to a plain
%       number (ses-1, ses-01, ses-2, ...), the numeric order is used
%       automatically, no option needed.
%     - otherwise the order falls back to alphabetical, WITH A WARNING,
%       since that is a guess that may not match chronological reality.
%     - .sesorder overrides both: a comma separated list of "label:rank"
%       pairs, e.g.  'pre:1,post:2,follow-up:3'.  The 'ses-' prefix on
%       labels is optional. Only groups whose labels are fully covered by
%       .sesorder use it; other groups still use numeric/alphabetical
%       detection.
%     - whenever the alphabetical fallback is used (or .sesorder does not
%       fully cover a group), the report prints a ready-to-paste
%       "label:rank" suggestion built from the exact labels found on disk,
%       numbered by the guessed order. Copying it into .sesorder and only
%       correcting the numbers avoids ever having to retype - and risk
%       misspelling - a session label by hand.
%     - independently of the above, whenever the T1w JSON sidecars carry
%       AcquisitionDateTime (or AcquisitionDate/AcquisitionTime), the
%       chosen order is cross-checked against the real scan dates and a
%       warning is raised on disagreement. This is a sanity check only and
%       never changes the order itself (DICOM dates can be anonymized or
%       shifted), so it never fires unless dates are actually available and
%       actually disagree.
%
%   out               .. result structure
%    .bidsdir         .. resolved dataset root
%    .files           .. all matching files (cellstr, absolute paths)
%    .sub / .ses      .. per-file subject / session label
%    .subjects        .. unique subject labels (in file order)
%    .nses            .. number of distinct sessions per subject
%    .cross           .. files of subjects with <= 1 session
%                        -> feed into the cross-sectional pipeline
%    .long            .. files of subjects with >= 2 sessions
%    .longsubjects    .. 1xS cell, one cellstr of files per longitudinal
%                        subject -> feed into the longitudinal pipeline
%    .longsublabels   .. labels belonging to .longsubjects
%    .timepointgroups .. 1xG struct array, one entry per distinct SET of
%                        session labels among the longitudinal subjects
%                        (e.g. all subjects with exactly {ses-1,ses-2,ses-3}
%                        form one group; {ses-pre,ses-post} forms another).
%                        Subjects whose session labels repeat (e.g. two
%                        runs under the same session) are excluded and
%                        reported, since they cannot be aligned to a single
%                        timepoint slot.
%     .sessions       .. 1xN cellstr, session labels in chronological order
%     .subjects       .. 1xM cellstr, subject labels, same order in every
%                        timepoint of this group
%     .files          .. 1xN cell of Mx1 cellstr, one per timepoint, in
%                        .subjects order -> feed into the "Timepoints" mode
%                        of the longitudinal pipeline, one .files{i} per
%                        timepoint
%     .orderSource    .. 'numeric' | 'user' | 'alpha-fallback'
%    .missing         .. report of things worth telling the user, see
%                        cat_io_BIDSquery_report
%
% Example:
%   out = cat_io_BIDSquery('/data/ds001', struct('suffix','T1w'));
%   matlabbatch{1}.spm.tools.cat.estwrite.data = out.cross;
%
% See also cat_io_BIDS, cat_conf_BIDSinput, cat_vol_findfiles
% ______________________________________________________________________
%
% BIDS input add-on for CAT12 (fork).
% Based on the CAT12 toolbox by Christian Gaser and Robert Dahnke,
% Structural Brain Mapping Group (https://neuro-jena.github.io).
% ______________________________________________________________________

  %#ok<*AGROW>

  if nargin < 1 || isempty(bidsdir)
    bidsdir = spm_select(1,'dir','Select the BIDS dataset root (contains sub-*)');
  end
  if nargin < 2, opt = struct(); end

  % -- defaults -------------------------------------------------------
  def.suffix    = {'T1w'};
  def.sub       = {};
  def.ses       = {};
  def.acq       = '';
  def.run       = '';
  def.tsvfilter = '';
  def.sesorder  = '';
  def.verb      = 1;
  opt = cat_io_checkinopt(opt,def);

  opt.suffix = cellstr(opt.suffix);
  opt.sub    = normalizeLabels(opt.sub,'sub-');
  opt.ses    = normalizeLabels(opt.ses,'ses-');
  opt.sesordermap = parseSesOrder(opt.sesorder);

  bidsdir = char(bidsdir);
  if ~isempty(bidsdir) && bidsdir(end) == filesep, bidsdir(end) = []; end

  out          = struct();
  out.bidsdir  = bidsdir;
  out.opt      = opt;
  out.missing  = emptyReport();

  if ~exist(bidsdir,'dir')
    error('cat_io_BIDSquery:noDir','BIDS directory "%s" does not exist.',bidsdir);
  end

  % A raw BIDS root must contain sub-* directories. We only warn rather
  % than fail, because valid-but-unusual layouts should still be usable.
  if ~exist(fullfile(bidsdir,'dataset_description.json'),'file')
    out.missing.no_dataset_description = true;
  end

  subdirs = cat_vol_findfiles(bidsdir,'sub-*',struct('dirs',1,'depth',1));
  if isempty(subdirs)
    out.missing.no_subject_dirs = true;
    out = finalize(out,{},opt);
    cat_io_BIDSquery_report(out);
    return
  end

  % -- participants.tsv filter ----------------------------------------
  keepsub = {}; usetsv = false;
  if ~isempty(opt.tsvfilter)
    ptsv = fullfile(bidsdir,'participants.tsv');
    if ~exist(ptsv,'file')
      out.missing.no_participants_tsv = true;
    else
      [keepsub, tsvmiss] = filterParticipants(ptsv, opt.tsvfilter);
      out.missing.tsv_unknown_column = tsvmiss.unknown_column;
      out.missing.tsv_excluded       = tsvmiss.excluded;
      % An unreadable table or a missing column must not silently exclude
      % every subject - in that case the filter is genuinely ignored, which
      % is what the report tells the user.
      out.missing.tsv_unreadable     = tsvmiss.unreadable;
      usetsv = isempty(tsvmiss.unknown_column) && ~tsvmiss.unreadable;
    end
  end

  % -- collect files ---------------------------------------------------
  files = {};
  for si = 1:numel(subdirs)
    [~,sublabel] = fileparts(subdirs{si});

    if ~isempty(opt.sub) && ~any(strcmpi(sublabel,opt.sub)), continue; end
    if usetsv && ~any(strcmpi(sublabel,keepsub))
      out.missing.tsv_filtered_out{end+1} = sublabel; continue;
    end

    % anat dirs live either in sub-*/anat or sub-*/ses-*/anat
    anatdirs = cat_vol_findfiles(subdirs{si},'anat',struct('dirs',1,'maxdepth',2));
    if isempty(anatdirs)
      out.missing.no_anat_dir{end+1} = sublabel; continue;
    end

    subfiles = {};
    for ai = 1:numel(anatdirs)
      for xi = 1:numel(opt.suffix)
        % .nii and .nii.gz are both valid BIDS; CAT12 handles both.
        subfiles = [subfiles; cat_vol_findfiles(anatdirs{ai}, ...
          sprintf('*_%s.nii',opt.suffix{xi}), struct('depth',1))];
        subfiles = [subfiles; cat_vol_findfiles(anatdirs{ai}, ...
          sprintf('*_%s.nii.gz',opt.suffix{xi}), struct('depth',1))];
      end
    end

    if isempty(subfiles)
      out.missing.no_matching_file{end+1} = sublabel; continue;
    end

    files = [files; subfiles];
  end

  % -- entity filters (ses/acq/run) ------------------------------------
  keep = true(numel(files),1);
  for fi = 1:numel(files)
    ent = parseEntities(files{fi});
    if ~isempty(opt.ses)
      if isempty(ent.ses) || ~any(strcmpi(['ses-' ent.ses],opt.ses)), keep(fi) = false; end
    end
    if ~isempty(opt.acq) && isempty(regexpi(ent.acq,opt.acq,'once')), keep(fi) = false; end
    if ~isempty(opt.run) && isempty(regexpi(ent.run,opt.run,'once')), keep(fi) = false; end
  end
  files = files(keep);

  out = finalize(out,files,opt);

  if opt.verb, cat_io_BIDSquery_report(out,opt.verb); end
end
%==========================================================================
function out = finalize(out,files,opt)
%finalize. Derive per-file entities and the cross/long split.

  % Natural sort: the longitudinal pipeline relies on the timepoint order,
  % and a plain alphabetical sort would put ses-10 before ses-2.
  files = natsortunique(files(:));
  out.files = files;
  out.sub   = cell(numel(files),1);
  out.ses   = cell(numel(files),1);

  for fi = 1:numel(files)
    ent = parseEntities(files{fi});
    % keep the full BIDS labels ('sub-01', not '01') so that reports and
    % dependency names match what the user sees on disk
    out.sub{fi} = ['sub-' ent.sub];
    out.ses{fi} = ent.ses;
  end

  % Session-less data counts as a single session so that a dataset without
  % any ses-* level is treated as cross-sectional rather than as an error.
  ses = out.ses;
  ses(cellfun(@isempty,ses)) = {'_nosession_'};

  [out.subjects,~,subidx] = unique(out.sub,'stable');
  out.nses          = zeros(numel(out.subjects),1);
  out.cross         = {};
  out.long          = {};
  out.longsubjects  = {};
  out.longsublabels = {};

  for si = 1:numel(out.subjects)
    sel  = subidx == si;
    nses = numel(unique(ses(sel)));
    out.nses(si) = nses;

    if nses <= 1
      % <=1 session -> cross-sectional. Note that several runs within one
      % session are still cross-sectional; the longitudinal pipeline needs
      % genuinely separate sessions.
      out.cross = [out.cross; out.files(sel)];
      if sum(sel) > 1
        out.missing.multiple_runs_single_session{end+1} = out.subjects{si};
      end
    else
      out.long                    = [out.long; out.files(sel)];
      out.longsubjects{end+1}     = out.files(sel);
      out.longsublabels{end+1}    = out.subjects{si};
    end
  end

  out.ncross = numel(out.cross);
  out.nlong  = numel(out.long);

  [out.timepointgroups, out.missing] = buildTimepointGroups(out, ses, subidx, opt);
end
%==========================================================================
function [tpg, missing] = buildTimepointGroups(out, ses, subidx, opt)
%buildTimepointGroups. Group longitudinal subjects by their session-label
% set, order each group's sessions, and align files into per-timepoint
% lists with a consistent subject order.
%
% missing is out.missing threaded through and returned explicitly: structs
% are pass-by-value in MATLAB/Octave, so mutating out.missing inside this
% function would otherwise silently vanish when it returns.

  missing = out.missing;
  tpg = struct('sessions',{},'subjects',{},'files',{},'orderSource',{});

  % -- collect each longitudinal subject's own (label -> file) pairs -----
  subsessions = {};   % {si}.labels, {si}.files, aligned 1:1
  for si = 1:numel(out.subjects)
    sel = subidx == si;
    if out.nses(si) <= 1, continue; end

    slabels = ses(sel);
    sfiles  = out.files(sel);
    if numel(unique(slabels)) < numel(slabels)
      % a duplicate session label (e.g. two runs under one session) cannot
      % be aligned to a single timepoint slot
      missing.timepoint_duplicate_session{end+1} = out.subjects{si};
      continue
    end

    subsessions{end+1} = struct('sub',out.subjects{si},'labels',{slabels},'files',{sfiles}); %#ok<AGROW>
  end
  if isempty(subsessions), return; end

  % -- group by the exact set of session labels ---------------------------
  groupkeys = cellfun(@(s) strjoin(sort(lower(s.labels)),'|'), subsessions, 'UniformOutput', false);
  [ukeys,~,gidx] = unique(groupkeys);

  for gi = 1:numel(ukeys)
    members = subsessions(gidx == gi);
    labels  = members{1}.labels;   % identical set for every member by construction

    [orderedLabels, orderSource, covered] = orderSessionLabels(labels, opt.sesordermap);
    % A ready-to-paste "label:rank" suggestion built from the REAL detected
    % labels (never from what the user typed), so fixing a wrong guess only
    % means editing numbers - never retyping a label and risking a typo.
    suggestion = struct('labels',{strjoin(orderedLabels,',')}, 'sesorder',{suggestSesOrder(orderedLabels)});
    if ~isempty(opt.sesordermap) && ~covered
      missing.timepoint_order_partial(end+1) = suggestion;
    end
    if strcmp(orderSource,'alpha-fallback')
      missing.timepoint_order_fallback(end+1) = suggestion;
    end

    % Basic sanity check: if the T1w JSON sidecars carry AcquisitionDateTime
    % (or AcquisitionDate/AcquisitionTime), compare the real scan dates
    % against the chosen order and warn on disagreement. This never changes
    % the order itself - DICOM dates can be anonymized/shifted, so an
    % automatic decision should not be built on them - but a mismatch is a
    % strong, actionable signal that the order (or the data) may be wrong.
    missing.timepoint_order_date_mismatch = [missing.timepoint_order_date_mismatch, ...
      checkAcquisitionDates(members, orderedLabels)];

    msubjects = cellfun(@(m) m.sub, members, 'UniformOutput', false);
    mfiles    = cell(1,numel(orderedLabels));
    for ti = 1:numel(orderedLabels)
      mfiles{ti} = cell(numel(members),1);
      for mi = 1:numel(members)
        lidx = find(strcmpi(members{mi}.labels, orderedLabels{ti}),1);
        mfiles{ti}{mi} = members{mi}.files{lidx};
      end
    end

    tpg(end+1) = struct( ...
      'sessions',    {orderedLabels}, ...
      'subjects',    {msubjects}, ...
      'files',       {mfiles}, ...
      'orderSource', orderSource );
  end
end
%==========================================================================
function mismatches = checkAcquisitionDates(members, orderedLabels)
%checkAcquisitionDates. Warn-only cross-check of the chosen session order
% against real acquisition dates from the T1w JSON sidecars, per subject.
% Silently skipped for a subject whenever any date in that subject's
% sequence is missing or unparseable - this is a sanity check, not an
% ordering method, so partial data must never produce a false positive.

  mismatches = {};
  for mi = 1:numel(members)
    m = members{mi};
    dates = nan(1,numel(orderedLabels));
    for ti = 1:numel(orderedLabels)
      lidx = find(strcmpi(m.labels, orderedLabels{ti}),1);
      dates(ti) = readAcquisitionDate(m.files{lidx});
    end
    if any(isnan(dates)), continue; end

    if ~issorted(dates)
      [~,dateidx] = sort(dates);
      mismatches{end+1} = sprintf('%s: label order [%s] but acquisition dates suggest [%s]', ...
        m.sub, strjoin(orderedLabels,','), strjoin(orderedLabels(dateidx),',')); %#ok<AGROW>
    end
  end
end
%==========================================================================
function dn = readAcquisitionDate(niifile)
%readAcquisitionDate. Serial date number from a T1w JSON sidecar, or NaN.
% Looks for AcquisitionDateTime, falling back to AcquisitionDate (+
% AcquisitionTime). Never errors - a missing/malformed/absent sidecar is
% the expected common case, not a failure.

  dn = NaN;

  [pth,nam,ext] = fileparts(niifile);
  if strcmpi(ext,'.gz'), [~,nam] = fileparts(nam); end
  jsonfile = fullfile(pth,[nam '.json']);
  if ~exist(jsonfile,'file'), return; end

  fid = fopen(jsonfile,'r');
  if fid < 0, return; end
  raw = fread(fid,inf,'*char')';
  fclose(fid);

  try
    S = jsondecode(raw);
  catch
    return
  end
  if ~isstruct(S), return; end

  str = '';
  if isfield(S,'AcquisitionDateTime') && ~isempty(S.AcquisitionDateTime)
    str = S.AcquisitionDateTime;
  elseif isfield(S,'AcquisitionDate') && ~isempty(S.AcquisitionDate)
    str = S.AcquisitionDate;
    if isfield(S,'AcquisitionTime') && ~isempty(S.AcquisitionTime)
      str = [str 'T' S.AcquisitionTime];
    end
  end
  if isempty(str) || ~ischar(str), return; end

  % strip fractional seconds and any trailing timezone marker - only the
  % relative order matters here, sub-second precision is not needed
  str = regexprep(str,'\.\d+','');
  str = regexprep(str,'Z$','');

  fmts = {'yyyy-mm-ddTHH:MM:SS','yyyy-mm-dd HH:MM:SS','yyyy-mm-dd'};
  for fi = 1:numel(fmts)
    try
      dn = datenum(str, fmts{fi}); %#ok<DATNM>
      return
    catch
    end
  end
end
%==========================================================================
function s = suggestSesOrder(orderedLabels)
%suggestSesOrder. Build a copy-pasteable "label:rank" string from labels
% exactly as found on disk, numbered in the given (already decided) order.
% Meant to be pasted into the "Session order" option: only the numbers may
% need correcting, the label spelling is guaranteed to match the dataset.

  parts = cell(1,numel(orderedLabels));
  for i = 1:numel(orderedLabels)
    parts{i} = sprintf('%s:%d', orderedLabels{i}, i);
  end
  s = strjoin(parts,',');
end
%==========================================================================
function [orderedLabels, orderSource, covered] = orderSessionLabels(labels, sesordermap)
%orderSessionLabels. Determine chronological order for one label set.

  labels = labels(:)';

  % user override, only if it fully covers this label set
  covered = ~isempty(sesordermap) && all(isKeyCI(sesordermap, labels));
  if covered
    ranks = cellfun(@(l) valueCI(sesordermap,l), labels);
    [~,idx] = sort(ranks);
    orderedLabels = labels(idx);
    orderSource   = 'user';
    return
  end

  % numeric: every label reduces to a plain integer (optionally 'ses-' led)
  nums = nan(size(labels));
  isnum = true;
  for i = 1:numel(labels)
    l = labels{i};
    if strncmpi(l,'ses-',4), l = l(5:end); end
    if isempty(regexp(l,'^\d+$','once')), isnum = false; break; end
    nums(i) = str2double(l);
  end
  if isnum
    [~,idx] = sort(nums);
    orderedLabels = labels(idx);
    orderSource   = 'numeric';
    return
  end

  % last resort: alphabetical, flagged so the caller can warn
  [~,idx] = sort(lower(labels));
  orderedLabels = labels(idx);
  orderSource   = 'alpha-fallback';
end
%==========================================================================
function map = parseSesOrder(str)
%parseSesOrder. Parse "label:rank,label:rank,..." into a containers.Map.
% containers.Map is available since MATLAB R2008b and in all supported
% Octave versions, so no portability fallback is needed.

  map = containers.Map('KeyType','char','ValueType','double');
  str = strtrim(str);
  if isempty(str), return; end

  items = strsplit(str,',');
  for i = 1:numel(items)
    kv = strsplit(strtrim(items{i}),':');
    if numel(kv) ~= 2
      error('cat_io_BIDSquery:badSesOrder', ...
        ['Cannot parse session order "%s". Expected comma separated ' ...
         '"label:rank" pairs, e.g. "pre:1,post:2,follow-up:3".'], str);
    end
    label = strtrim(kv{1});
    if strncmpi(label,'ses-',4), label = label(5:end); end
    rank = str2double(strtrim(kv{2}));
    if isnan(rank)
      error('cat_io_BIDSquery:badSesOrder', ...
        'Rank for session label "%s" is not a number.', kv{1});
    end
    map(lower(label)) = rank;
  end
end
%==========================================================================
function tf = isKeyCI(map, labels)
%isKeyCI. True per label if a case-insensitive, 'ses-'-stripped key exists.
  tf = false(size(labels));
  for i = 1:numel(labels)
    l = labels{i};
    if strncmpi(l,'ses-',4), l = l(5:end); end
    tf(i) = isKey(map, lower(l));
  end
end
%==========================================================================
function v = valueCI(map, label)
%valueCI. Look up a label the same way isKeyCI matched it.
  if strncmpi(label,'ses-',4), label = label(5:end); end
  v = map(lower(label));
end
%==========================================================================
function files = natsortunique(files)
%natsortunique. unique() with a natural (human) ordering of digit groups.
% Every digit group is zero-padded in a temporary sort key only, so that
% ses-2 sorts before ses-10 as a user would expect.

  files = unique(files);
  if numel(files) < 2, return; end

  % Built without the ${...} dynamic regexprep expression, which MATLAB
  % supports but Octave does not.
  keys = cell(size(files));
  for i = 1:numel(files)
    s = files{i};
    [tok,startix,endix] = regexp(s,'\d+','match','start','end');
    k = ''; last = 0;
    for t = 1:numel(tok)
      k = [k s(last+1:startix(t)-1) sprintf('%012d',str2double(tok{t}))]; %#ok<AGROW>
      last = endix(t);
    end
    keys{i} = [k s(last+1:end)];
  end
  [~,idx] = sort(keys);
  files = files(idx);
end
%==========================================================================
function ent = parseEntities(file)
%parseEntities. Extract BIDS entities from a filename and its path.
% The filename is authoritative; the path is only a fallback, because a
% BIDS filename must carry sub- and ses- itself.

  ent = struct('sub','','ses','','acq','','run','','suffix','');

  [pth,nam] = fileparts(file);
  [~,nam2]  = fileparts(nam);           % strip the second ext of .nii.gz
  if ~isempty(nam2), nam = nam2; end

  parts = strsplit(nam,'_');
  for pi = 1:numel(parts)
    kv = strsplit(parts{pi},'-');
    if numel(kv) >= 2
      key = lower(kv{1});
      val = strjoin(kv(2:end),'-');
      if isfield(ent,key), ent.(key) = val; end
    elseif pi == numel(parts)
      ent.suffix = parts{pi};            % trailing token without '-' = suffix
    end
  end

  % fall back to the directory names if the filename is incomplete
  if isempty(ent.sub) || isempty(ent.ses)
    sdirs = strsplit(pth,filesep);
    for di = numel(sdirs):-1:1
      d = sdirs{di};
      if isempty(ent.ses) && strncmpi(d,'ses-',4), ent.ses = d(5:end); end
      if isempty(ent.sub) && strncmpi(d,'sub-',4), ent.sub = d(5:end); end
    end
  end
end
%==========================================================================
function [keep, miss] = filterParticipants(ptsv, expr)
%filterParticipants. Apply a "column op value" filter to participants.tsv.

  keep = {};
  miss = struct('unknown_column','','excluded',{{}},'unreadable',false);

  tok = regexp(strtrim(expr),'^(\S+)\s*(==|~=|!=|>=|<=|>|<)\s*(.+)$','tokens','once');
  if isempty(tok)
    error('cat_io_BIDSquery:badFilter', ...
      ['Cannot parse participants filter "%s". ' ...
       'Expected "column op value", e.g. "group == patient".'], expr);
  end
  [col, op, val] = deal(tok{1}, tok{2}, strtrim(tok{3}));
  if strcmp(op,'!='), op = '~='; end

  T = readTSV(ptsv);
  if isempty(T), miss.unreadable = true; return; end

  hdr    = T(1,:);
  idcol  = find(strcmpi(hdr,'participant_id'),1);
  valcol = find(strcmpi(hdr,col),1);
  if isempty(idcol),  miss.unknown_column = 'participant_id'; return; end
  if isempty(valcol), miss.unknown_column = col; return; end

  % == and ~= are always literal string comparisons, even when both sides
  % happen to parse as numbers. BIDS labels (session_id, run, site, etc.)
  % are strings by definition and a leading zero is part of the label, e.g.
  % session_id "01" must NOT equal "1". Only the ordering operators
  % (>,>=,<,<=), which have no string meaning, use numeric parsing.
  isOrder = any(strcmp(op,{'>','>=','<','<='}));
  refnum  = str2double(val);
  for ri = 2:size(T,1)
    id   = T{ri,idcol};
    cell_= T{ri,valcol};
    if isempty(id), continue; end

    if isOrder
      cellnum = str2double(cell_);
      if isnan(refnum) || isnan(cellnum)
        ok = false;   % ordering is undefined for non-numeric values
      else
        ok = compareNum(cellnum, op, refnum);
      end
    else
      ok = compareStr(cell_, op, val);
    end

    if ok
      keep{end+1} = id;
    else
      miss.excluded{end+1} = id;
    end
  end
end
%==========================================================================
function ok = compareNum(a,op,b)
  switch op
    case '==', ok = a == b;   case '~=', ok = a ~= b;
    case '>',  ok = a >  b;   case '>=', ok = a >= b;
    case '<',  ok = a <  b;   case '<=', ok = a <= b;
    otherwise, ok = false;
  end
end
%==========================================================================
function ok = compareStr(a,op,b)
% Ordering operators are meaningless for strings -> treated as no match.
  switch op
    case '==', ok =  strcmpi(strtrim(a),b);
    case '~=', ok = ~strcmpi(strtrim(a),b);
    otherwise, ok = false;
  end
end
%==========================================================================
function T = readTSV(fname)
%readTSV. Minimal tab-separated reader returning a cell matrix.
% Deliberately dependency-free (cat_io_csv is comma-oriented) and tolerant
% of ragged rows, which are common in hand-edited participants.tsv files.

  T = {};
  fid = fopen(fname,'r');
  if fid < 0, return; end
  c = textscan(fid,'%s','Delimiter','\n','Whitespace','');
  fclose(fid);
  lines = c{1};
  lines = lines(~cellfun(@isempty,lines));
  if isempty(lines), return; end

  % Strip a UTF-8 BOM, which spreadsheet tools (e.g. Excel) commonly add
  % and which otherwise corrupts the "participant_id" header match.
  bom = char([239 187 191]);
  if strncmp(lines{1}, bom, numel(bom))
    lines{1} = lines{1}(numel(bom)+1:end);
  end

  rows = cellfun(@(l) strsplit(l,'\t','CollapseDelimiters',false), lines, ...
    'UniformOutput', false);
  ncol = max(cellfun(@numel,rows));
  T    = repmat({''},numel(rows),ncol);
  for ri = 1:numel(rows)
    T(ri,1:numel(rows{ri})) = rows{ri};
  end
end
%==========================================================================
function L = normalizeLabels(L,prefix)
%normalizeLabels. Accept '01', 'sub-01' and comma separated lists alike.

  if isempty(L), L = {}; return; end
  if ischar(L), L = strtrim(strsplit(L,',')); end
  L = cellstr(L);
  L = L(~cellfun(@isempty,L));
  for i = 1:numel(L)
    if ~strncmpi(L{i},prefix,numel(prefix))
      L{i} = [prefix L{i}];
    end
  end
end
%==========================================================================
function r = emptyReport()
  r = struct( ...
    'no_dataset_description',      false, ...
    'no_subject_dirs',             false, ...
    'no_participants_tsv',         false, ...
    'tsv_unknown_column',          '', ...
    'tsv_unreadable',              false, ...
    'tsv_excluded',                {{}}, ...
    'tsv_filtered_out',            {{}}, ...
    'no_anat_dir',                 {{}}, ...
    'no_matching_file',            {{}}, ...
    'multiple_runs_single_session',{{}}, ...
    'timepoint_duplicate_session', {{}}, ...
    'timepoint_order_fallback',    struct('labels',{},'sesorder',{}), ...
    'timepoint_order_partial',     struct('labels',{},'sesorder',{}), ...
    'timepoint_order_date_mismatch',{{}} );
end
