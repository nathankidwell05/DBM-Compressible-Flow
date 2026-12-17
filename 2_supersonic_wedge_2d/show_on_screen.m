function show_on_screen(fig, name)
% Open a saved figure on screen, as a tab named after its file in MATLAB's Figures window, so
% a dozen graphs share one window.  Undock a tab, or open the PNG, to see it at full size.
set(fig, 'Name', erase(name, '.png'), 'NumberTitle', 'off');
if usejava('desktop'); fig.WindowStyle = 'docked'; end
fig.Visible = 'on';
end
