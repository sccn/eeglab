function ctl = answer_chanedit_windows(locFile, mode)
% ANSWER_CHANEDIT_WINDOWS - Answer pop_chanedit() windows with a MATLAB timer.
%   mode: 'lookup', 'import', 'cancel', or 'default' (keep the import checkbox as shown)

  ticks = 0;
  maxTicks = 400;
  lookupDone = false;
  editorDone = false;
  editorChans = [];
  askedQuestion = false;
  timedOut = false;
  readyFig = [];

  tmr = timer('ExecutionMode', 'fixedSpacing', ...
    'Period', 0.1, ...
    'StartDelay', 0.1, ...
    'TimerFcn', @onTick);

  ctl.cleanup = onCleanup(@stopAll);
  ctl.stop = @stopAll;
  ctl.state = @getState;

  start(tmr);

  function st = getState()
    st = struct( ...
      'lookupDone', lookupDone, ...
      'editorDone', editorDone, ...
      'editorChans', editorChans, ...
      'askedQuestion', askedQuestion, ...
      'timedOut', timedOut);
  end

  function onTick(~, ~)
    ticks = ticks + 1;
    if ticks >= maxTicks
      timedOut = true;
      stop(tmr);
      closeChaneditFigures();
      return;
    end

    figs = get(0, 'Children');
    for k = 1:numel(figs)
      f = figs(k);
      if ~ishandle(f) || ~strcmp(get(f, 'visible'), 'on')
        continue;
      end
      if isempty(findobj(f, 'type', 'axes', 'visible', 'off'))
        continue;
      end
      figName = get(f, 'name');
      if strncmp(figName, 'Look up', 7)
        ok = findobj(f, 'tag', 'ok');
        elec = findobj(f, 'tag', 'elec');
        chk = findobj(f, 'style', 'checkbox');
        if ~isempty(ok) && ~isempty(elec) && ~isempty(chk)
          if ~isequal(readyFig, f)
            readyFig = f;
            return;
          end
          lookupDone = true;
          if strcmp(mode, 'cancel')
            close(f);
          else
            set(elec, 'string', locFile);
            if ~strcmp(mode, 'default')
              set(chk, 'value', double(strcmp(mode, 'import')));
            end
            set(ok, 'userdata', sprintf('retuninginputui_%d', ticks));
          end
          return;
        end
      elseif strncmp(figName, 'Edit channel', 12)
        ok = findobj(f, 'tag', 'ok');
        if ~isempty(ok)
          cb = get(ok, 'callback');
          if ischar(cb) && ~isempty(strfind(cb, 'return'))
            if ~isequal(readyFig, f)
              readyFig = f;
              return;
            end
            ud = get(f, 'userdata');
            if ~editorDone
              editorChans = ud.chans;
            end
            editorDone = true;
            if ud.nchansori ~= 0 && ud.nchansori ~= numel(eeg_checkchanlocs(ud.chans))
              % Avoid modal questdlg2 deadlock inside TimerFcn when count mismatches.
              askedQuestion = true;
              close(f);
            else
              runOkCallback(f, cb);
              % If Ok ran before inputgui reached waitfor, signal a new value on retry.
              if strcmp(get(ok, 'userdata'), 'stop')
                set(ok, 'userdata', sprintf('stop_%d', ticks));
              end
            end
            return;
          end
        end
      end
    end
  end

  function stopAll()
    if ~isempty(tmr) && isvalid(tmr)
      stop(tmr);
      delete(tmr);
    end
    closeChaneditFigures();
  end
end

function runOkCallback(fig_, cb_)
  eval(strrep(cb_, 'gcbf', 'fig_'));
end

function closeChaneditFigures()
  figs = get(0, 'Children');
  for k = 1:numel(figs)
    f = figs(k);
    if ishandle(f)
      figName = get(f, 'name');
      if strncmp(figName, 'Look up', 7) || strncmp(figName, 'Edit channel', 12) || strcmp(figName, 'Confirmation')
        delete(f);
      end
    end
  end
end
