function config = read_config(config_source)
%READ_CONFIG Read a JSON configuration file or validate a config struct.

if isstruct(config_source)
    config = config_source;
    return
end

config_path = string(config_source);
if ~isfile(config_path)
    error("agrann:ConfigNotFound", "Configuration file not found: %s", config_path);
end

config = jsondecode(fileread(config_path));
config.config_path = char(config_path);
end
