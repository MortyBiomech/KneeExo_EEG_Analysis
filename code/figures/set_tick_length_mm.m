function set_tick_length_mm(fig, tickMM)
%SET_TICK_LENGTH_MM  Give every visible axes in FIG the same physical tick length.
%
%   SET_TICK_LENGTH_MM(FIG, TICKMM) sets the major ticks to TICKMM millimetres.
%   MATLAB defines TickLength as a fraction of the longer side of the axes, so
%   the same TickLength gives different lengths in panels of different size.
%   Use p.plot.tickLengthMM (ersp_params) for TICKMM. Call it after the axes
%   have their final size and before EXPORTGRAPHICS.
%
%   Part of the KneeExo-EEG analysis code.

    for ax = findall(fig, 'Type', 'axes')'
        if strcmp(char(ax.Visible), 'off'), continue; end
        pos = getpixelposition(ax);                                % pixels
        sideMM = max(pos(3:4)) / get(groot, 'ScreenPixelsPerInch') * 25.4;
        ax.TickLength = [tickMM / sideMM, ax.TickLength(2)];
    end
end
