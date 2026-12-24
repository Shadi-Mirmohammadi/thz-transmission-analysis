function save_figure(file)
% Save the current figure on a white background, also when MATLAB runs in its dark theme.
if isprop(gcf, 'Theme'), set(gcf, 'Theme', 'light'), end        % the property exists since R2025a
set(findall(gcf, '-property', 'FontSize'), 'FontSize', 13)
exportgraphics(gcf, file, 'Resolution', 200)
end
