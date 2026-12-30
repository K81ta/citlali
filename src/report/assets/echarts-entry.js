// Rebuild and verify with python3 maintenance/rebuild_frontend.py (see --help).
import { use, init, connect } from "echarts/core";
import { LineChart, BarChart } from "echarts/charts";
import {
  GridComponent, TooltipComponent, AxisPointerComponent, LegendComponent,
  DataZoomInsideComponent, MarkAreaComponent, MarkLineComponent, AriaComponent,
} from "echarts/components";
import { SVGRenderer, CanvasRenderer } from "echarts/renderers";

use([
  LineChart, BarChart, GridComponent, TooltipComponent, AxisPointerComponent,
  LegendComponent, DataZoomInsideComponent, MarkAreaComponent, MarkLineComponent,
  AriaComponent, SVGRenderer, CanvasRenderer,
]);
export { init, connect };
