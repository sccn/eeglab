assert(exist('dipfitdefs', 'file') == 2);
dipfitdefs;
defaults = struct('hdmfile', template_models(2).hdmfile, ...
                  'mrifile', template_models(2).mrifile, ...
                  'chanfile', template_models(2).chanfile, ...
                  'coordformat', 'MNI', 'coord_transform', [0 0 0 0 0 -pi/2 1 1 1]);

% Field, saved value, local template index (0 keeps the saved value).
cases = {
  'hdmfile'  '/anywhere/standard_bem.mat'                          0
  'mrifile'  '/data/sub-02/anat/sub-02_T1w.nii.gz'                0
  'chanfile' '/anywhere/standard_1020.elc'                         0
  'hdmfile'  'C:\old\dipfit2.2\standard_BEM\standard_vol.mat'     2
  'hdmfile'  '/old/dipfit2.3/standard_BESA/standard_BESA.mat'     1
  'mrifile'  '/old/dipfit2.3/standard_BESA/avg152t1.mat'          1
  'chanfile' '/old/dipfit2.3/standard_BEM/elec/standard_1005.elc' 2
  'hdmfile'  struct('unit', 'mm')                                 0
  'mrifile'  struct('unit', 'mm')                                 0
  'chanfile' EEG.chanlocs                                         0
};
for iCase = 1:size(cases, 1)
  field = cases{iCase, 1};
  model = cases{iCase, 3};
  EEG.dipfit = defaults;
  EEG.dipfit.(field) = cases{iCase, 2};
  expected = EEG.dipfit;
  if model
    expected.(field) = template_models(model).(field);
  end
  checked = eeg_checkset(EEG);
  assert(isequal(checked.dipfit.hdmfile, expected.hdmfile));
  assert(isequal(checked.dipfit.mrifile, expected.mrifile));
  assert(isequal(checked.dipfit.chanfile, expected.chanfile));
end
