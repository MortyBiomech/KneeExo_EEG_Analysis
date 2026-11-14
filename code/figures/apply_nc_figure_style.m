function info = apply_nc_figure_style(fig)
%APPLY_NC_FIGURE_STYLE  Enforce the Nature Communications figure minimums before export.
%
%   INFO = APPLY_NC_FIGURE_STYLE(FIG) sets every text-bearing object in FIG to
%   Arial, raises any font size below 5.2 pt to 5.2 pt (5.14 pt in the PDF), and raises any visible line
%   thinner than 1 pt to 1 pt, except axes and colorbar frames, which are set
%   to 0.5 pt, as is any line tagged 'nc_frame' (the dashed event line). Objects already above the minimums are left as
%   they are. INFO counts the objects changed in each category.
%
%   Nature Communications, How to submit: "The thinnest lines in the final
%   figure should be no smaller than one point wide", and figure lettering
%   should be a clear sans-serif typeface. The journal gives no number for the
%   smallest text; 5 pt at final size is the usual Nature Portfolio floor.
%
%   Both minimums hold only at the size the figure was drawn (88 or 180 mm
%   wide). Do not rescale the exported file afterwards.
%
%   Call it once, after the figure is complete and before EXPORTGRAPHICS.
%
%   An object whose Tag is 'nc_keep_linewidth' keeps its own line width. Use
%   it only for deliberate light strokes (per-participant traces, marker
%   halos). Nature Communications asks for at least 1 pt, so each exception
%   is a judgement the authors accept.

    % 5.2, not 5: the vector export quantizes text sizes in steps of 3/7 pt
    % (5 pt prints as 4.71 pt, 5.2 pt as 5.14 pt; checked 13 Nov 2026).
    MIN_FONT_PT = 5.2;
    MIN_LINE_PT = 1;
    % Axes boxes, ticks and colorbar frames at 0.5 pt (author decision, 13 Nov
    % 2026): lighter than the data, close to the ~0.4 pt frames in recent
    % Nature Communications papers (e.g. s41467-026-69580-0).
    FRAME_PT    = 0.5;
    FONT_NAME   = 'Arial';

    info = struct('fontName', 0, 'fontSize', 0, 'lineWidth', 0);

    % Typeface
    for h = findall(fig, '-property', 'FontName')'
        try
            if ~strcmp(get(h, 'FontName'), FONT_NAME)
                set(h, 'FontName', FONT_NAME);
                info.fontName = info.fontName + 1;
            end
        catch
        end
    end

    % Smallest text, compared in points whatever units the object uses
    for h = findall(fig, '-property', 'FontSize')'
        try
            oldUnits = '';
            if isprop(h, 'FontUnits')
                oldUnits = get(h, 'FontUnits');
                set(h, 'FontUnits', 'points');
            end
            if get(h, 'FontSize') < MIN_FONT_PT
                set(h, 'FontSize', MIN_FONT_PT);
                info.fontSize = info.fontSize + 1;
            end
            if ~isempty(oldUnits)
                set(h, 'FontUnits', oldUnits);
            end
        catch
        end
    end

    % Frames: every axes and colorbar, and any line tagged 'nc_frame' (the
    % dashed FlxE/ExtS event line), at FRAME_PT
    for h = [findall(fig, 'Type', 'axes'); findall(fig, 'Type', 'colorbar'); findall(fig, 'Tag', 'nc_frame')]'
        try
            if ~strcmp(get(h, 'Tag'), 'nc_keep_linewidth') && get(h, 'LineWidth') ~= FRAME_PT
                set(h, 'LineWidth', FRAME_PT);
                info.lineWidth = info.lineWidth + 1;
            end
        catch
        end
    end

    % Thinnest lines, only where a stroke is actually drawn (frames excluded)
    for h = findall(fig, '-property', 'LineWidth')'
        try
            if any(strcmp(get(h, 'Type'), {'axes', 'colorbar'})) || strcmp(get(h, 'Tag'), 'nc_frame'), continue; end
            if get(h, 'LineWidth') < MIN_LINE_PT && draws_stroke(h) ...
                    && ~strcmp(get(h, 'Tag'), 'nc_keep_linewidth')
                set(h, 'LineWidth', MIN_LINE_PT);
                info.lineWidth = info.lineWidth + 1;
            end
        catch
        end
    end

    % Bar baselines are not children of the axes, so FINDALL misses them.
    % DRAWNOW first: a baseline set before the figure has rendered is reset.
    drawnow;
    for h = findall(fig, 'Type', 'bar')'
        try
            bl = h.BaseLine;
            if strcmp(char(bl.Visible), 'on') && bl.LineWidth < MIN_LINE_PT
                bl.LineWidth = MIN_LINE_PT;
                info.lineWidth = info.lineWidth + 1;
            end
        catch
        end
    end

    fprintf('          apply_nc_figure_style: %d font names, %d font sizes, %d line widths raised\n', ...
        info.fontName, info.fontSize, info.lineWidth);
end

function tf = draws_stroke(h)
% True when the object's LineWidth changes something visible.
    tf = strcmp(char(get(h, 'Visible')), 'on');
    if ~tf, return; end
    hasMarker = isprop(h, 'Marker') && ~strcmp(get(h, 'Marker'), 'none');
    if isprop(h, 'LineStyle') && strcmp(get(h, 'LineStyle'), 'none') && ~hasMarker
        tf = false; return;
    end
    if isprop(h, 'EdgeColor')
        ec = get(h, 'EdgeColor');
        if ischar(ec) && strcmp(ec, 'none') && ~hasMarker
            tf = false; return;
        end
    end
end
