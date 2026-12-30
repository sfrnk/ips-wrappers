"""
Wave and RF code from the ports in the config file, so that they are given only once:

  port RF_IC, RF_LH or RF_EC          the wave
  NAME in the section of its component   the RF code. It cannot be wrong: the framework loads the class with this name

A component can have its config section under any name, IMPLEMENTATION says nothing about the code.
"""
PORTS = {'IC': 'RF_IC', 'LH': 'RF_LH', 'EC': 'RF_EC'}
CODES = ('TORIC', 'GENRAY', 'AORSA')


def used_ports(component):
    """Names of the ports in the config file which have a component"""
    ports = component.services.get_config_param('PORTS')
    return [n for n in ports['NAMES'].split() if n in ports and ports[n]['IMPLEMENTATION'].strip()]


def rf_port(component, wave):
    """Port of the RF code for this wave"""
    if wave not in PORTS:
        raise Exception('WAVE = %s is not implemented. Choices: %s' % (wave, ', '.join(PORTS)))
    if PORTS[wave] not in used_ports(component):
        raise Exception('WAVE = %s needs an RF code in port %s, which is missing in the config file' % (wave, PORTS[wave]))
    return PORTS[wave]


def rf_code(component, wave):
    """RF code for this wave: TORIC, GENRAY or AORSA"""
    port = rf_port(component, wave)
    code = component.services.get_port(port).get_class_name().upper()
    if code not in CODES:
        raise Exception('The component in port %s has NAME = %s. Choices: %s' % (port, code.lower(),
                                                                               ', '.join(c.lower() for c in CODES)))
    return code


def own_wave(component):
    """Wave of an RF component, from the port it is in"""
    for wave, port in PORTS.items():
        if port in used_ports(component) and component.services.get_port(port) == component.component_id:
            return wave
    raise Exception('The component %s must be in one of the ports %s' % (component.NAME, ', '.join(PORTS.values())))
