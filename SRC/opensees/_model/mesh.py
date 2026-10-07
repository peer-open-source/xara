

def block2D(self, *args, **kwds):
    if isinstance(args[5], list):
        return self._invoke_proc("block2D", *args, **kwds)

    # We have to imitate the OpenSeesPy parser, which
    # *requires* hard-coding the number of element args
    # expected by each element type. This is terribly
    # unstable and limited and should only be used when 
    # backwards compatibility with the original OpenSeesPy 
    # is absolutely necessary.
    elem_name = args[4]
    elem_argc = {
        "quad":         9,
        "stdquad":      9,

        "shell":        7,
        "shellmitc4":   7,

        "shellnldkgq":  7,
        "shelldkgq":    7,

        "bbarquad":     8,

        "enhancedquad": 9,

        "sspquad":      9
    }[elem_name.lower()] -1

    elem_args = list(args[5:elem_argc])

    nl  = '\n'
    ndm = self._call("getNDM")
    # loop over remaining args to form node coords
    node_args = f"""{{
        {nl.join(" ".join(map(str,args[elem_argc+i*(ndm+1):elem_argc+(i+1)*(ndm+1)])) for i in range(int(len(args[elem_argc:])/(ndm+1))))}
    }}"""

    return self._invoke_proc("block2D", *args[:5], elem_args, node_args)
