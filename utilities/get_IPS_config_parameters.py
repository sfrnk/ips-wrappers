#! /usr/bin/env python

"""
A simple wrapper to get global and component specific configuration parameters from an
IPS configuration file with one call.  Wraps exception handling, handling of optional
config parameters, and optional printing of parameter name/value.  For optional parameters
on call set optional=True, to turn off printing set verbose=False.  'self' must be passed
as an explicit argument.  e.g.
X = config.get_component_param(self, services, 'X', optional=True, verbose=False)

"""
# Working notes:
# Batchelor 4/21/2020: Copied futurized component from dbb4 branch
# 

# Try to get config parameter - wraps the exception handling for get_config_parameter()
def get_global_param(self, services, param_name, optional=False, verbose = True):

	try:
		value = services.get_config_param(param_name)
		if verbose: print(param_name, ' = ', value)
	except Exception :
		if optional: 
			print('optional config parameter ', param_name, ' not found')
			value = None
		else:
			message = 'required config parameter ', param_name, ' not found'
			print(message)
			services.exception(message)
			raise
	
	return value

# Try to get component specific config parameter - wraps the exception handling
def get_component_param(self, services, param_name, optional=False, verbose = True):

	if hasattr(self, param_name):
		value = getattr(self, param_name)
		if verbose: print(param_name, ' = ', value)
	elif optional:
		if verbose: print('optional config parameter ', param_name, ' not found')
		value = None
	else:
		message = 'required component config parameter ', param_name, ' not found'
		print(message)
		services.exception(message)
		raise
	
	return value


REQUIRED = object()


def get_param(component, name, default=REQUIRED, kind=str):
    """A parameter from the config section of the component or, if it is not there, from the global part of
    the config file. kind converts it: int, float, or bool for TRUE and FALSE"""
    value = getattr(component, name, None)
    if value is None:
        try:
            value = component.services.get_config_param(name, silent=True)
        except Exception:
            if default is REQUIRED:
                raise Exception('Parameter %s is missing in the config file' % name)
            return default
    if isinstance(value, list):          # the framework makes a list of a value with commas
        value = ' '.join(value)
    if kind is bool:
        return str(value).strip().lower() in ('true', '1', 'yes', 'y')
    return kind(value.strip() if isinstance(value, str) else value)
